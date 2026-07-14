#include <mpi.h>

// C headers
#include <assert.h>
#include <cerrno>
#include <csignal>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <dirent.h>
#include <fcntl.h>
#include <signal.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>


// C++ headers
#include <algorithm>
#include <atomic>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#include <queue>
#include <limits>

#ifdef _OPENMP
  #include <omp.h>
#else
  inline int omp_get_num_threads() { return 1; }
  inline int omp_get_thread_num()  { return 0; }
#endif

// Master-worker handshake signals
enum : int {
  TAG_THREADS_ANNOUNCE = 50,
  TAG_TASK_REQ      = 100,
  TAG_TASK_ASSIGN   = 101,
  TAG_RESULT_READY  = 200,
  TAG_NO_MORE_TASKS = 255
};
static std::mutex g_mpi_mtx;

//======================= Global path parameters =======================//
static const std::string kNodesBase = "/work-new/jjm/nodes";
static const std::string kGlueDir   = "wofost_glue_wrapper";
static const std::string launcher   = "/work-new/jjm/PE0915";

//========================== Small filesystem utils ====================//
static bool is_dir(const std::string& p) {
    struct stat st{};
    return ::stat(p.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
}
static bool is_file(const std::string& p) {
    struct stat st{};
    return ::stat(p.c_str(), &st) == 0 && S_ISREG(st.st_mode);
}
static std::string join_path(const std::string& a, const std::string& b) {
    if (a.empty()) return b;
    return (a.back() == '/') ? (a + b) : (a + "/" + b);
}
static std::string dirname_of(const std::string& p) {
    auto pos = p.find_last_of('/');
    if (pos == std::string::npos) return ".";
    return (pos == 0) ? "/" : p.substr(0, pos);
}
static void mkdir_p(const std::string& p) {
    if (p.empty() || p == "." || p == "/") return;
    if (is_dir(p)) return;
    mkdir_p(dirname_of(p));
    ::mkdir(p.c_str(), 0775); // ignore EEXIST
}
// Delete file if exists (returns 0 on success or if not present)
static int unlink_if(const std::string& p) {
    return is_file(p) ? ::unlink(p.c_str()) : 0;
}
static int rm_rf(const std::string& path) {
    std::ostringstream cmd; cmd << "rm -rf '" << path << "'";
    return std::system(("bash -lc \"" + cmd.str() + "\"").c_str());
}

//============================= String / TSV helpers ===================//
static std::string trim(const std::string& s) {
    size_t b = s.find_first_not_of(" \t\r\n");
    if (b == std::string::npos) return "";
    size_t e = s.find_last_not_of(" \t\r\n");
    return s.substr(b, e - b + 1);
}
static std::vector<std::string> split_delim(const std::string& s, const char delim) {
    std::vector<std::string> out; std::string cur;
    for (char c: s) { if (c==delim){ out.push_back(cur); cur.clear(); } else cur.push_back(c); }
    out.push_back(cur);
    return out;
}
static bool to_int(const std::string& s, int& v) {
    try { v = std::stoi(trim(s)); return true; } catch (...) { return false; }
}
static bool to_double(const std::string& s, double& v) {
    try { v = std::stod(trim(s)); return true; } catch (...) { return false; }
}

static void mpi_send_string(int dst, int tag, const std::string& s){
  int n = (int)s.size();
  MPI_Send(&n, 1, MPI_INT, dst, tag, MPI_COMM_WORLD);
  if (n) MPI_Send(s.data(), n, MPI_CHAR, dst, tag, MPI_COMM_WORLD);
}
static std::string mpi_recv_string(int src, int tag){
  MPI_Status st;
  int n=0; MPI_Recv(&n, 1, MPI_INT, src, tag, MPI_COMM_WORLD, &st);
  std::string s(n, '\0');
  if (n) MPI_Recv(&s[0], n, MPI_CHAR, src, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  return s;
}
static std::vector<std::string> split_ws(const std::string& line) {
    std::vector<std::string> tokens;
    std::istringstream iss(line);
    std::string tok;
    while (iss >> tok) tokens.push_back(tok);
    return tokens;
}

//=============================== Row schema ==========================//
struct RowIn {
    std::string sitecode, heading, yield_in;
    int year, use = 0, tpdate = 0;
    double nfert = 0.0;
};
// ---- status enums
enum class ThreadPhase : uint8_t {
  Unknown, Idle, Requested, Assigned, Running, ResultReadySent,
  NoMoreSent, NoMoreAcked, Terminated
};

enum class IoDir : uint8_t { Send, Recv };

// ---- one line in the history
struct MsgEvent {
  double t;           // MPI_Wtime()
  IoDir  dir;         // Send / Recv
  int    tag;         // raw MPI tag
  int    src = -1;    // source (for Recv) or dest (for Send)
  int    bytes = 0;   // payload size in bytes (0 ok)
  int    task_id = -1;// -1 if N/A
  int    tid = -1;    // thread id if known
  std::string note;   // small free-form context (label, filename, etc.)
};

// ---- per-rank, per-thread status + history
struct ThreadState {
  ThreadPhase phase = ThreadPhase::Unknown;
  std::vector<MsgEvent> hist;
};

struct RankState {
  int nthreads = 0;
  std::vector<ThreadState> th;     // size nthreads
  int no_more_sent_cnt = 0;        // book-keeping aggregate
  int assigned_cnt      = 0;
  int harvested_cnt     = 0;
};

// ---- global (master) registry
static std::vector<RankState> g_rank; // size = world_size
static std::mutex g_trace_mtx;        // protects g_rank

static bool read_row_for_task(const std::string& tsv, int task_id, RowIn& R) {
    std::ifstream fin(tsv);
    if (!fin) return false;
    std::string header; if (!std::getline(fin, header)) return false;
    auto hdr = split_delim(header, '\t');
    std::map<std::string,int> idx;
    for (int i = 0; i < (int)hdr.size(); ++i) {
        std::string k = hdr[i];
        for (auto& ch: k) ch = std::tolower(ch);
        idx[k] = i;
    }
    // skip to task row
    for (int i = 0; i < task_id; ++i) {
        std::string skip; if (!std::getline(fin, skip)) return false;
    }
    std::string line; if (!std::getline(fin, line)) return false;
    auto c = split_delim(line, '\t');

    auto gets=[&](const char* k, std::string& s){ if (idx.count(k)) s = trim(c[idx[k]]); };
    auto geti=[&](const char* k, int& v){ if (idx.count(k)) to_int(c[idx[k]], v); };
    auto getd=[&](const char* k, double& v){ if (idx.count(k)) to_double(c[idx[k]], v); };

    gets("sitecode", R.sitecode);
    geti("use",      R.use);
    gets("heading",  R.heading);
    gets("yield",    R.yield_in);
    geti("year",     R.year);
    geti("tpdate",   R.tpdate);
    getd("nfert",    R.nfert);
    return true;
}

//==================== Agro (.agro) builder (exact text) ==============//
static bool is_leap(int y){ return (y%4==0 && y%100!=0) || (y%400==0); }
static int mdays(int y,int m){
    static int d[12]={31,28,31,30,31,30,31,31,30,31,30,31};
    return (m==2)? d[1] + (is_leap(y)?1:0) : d[m-1];
}
static std::string ymd(int y,int m,int d){
    std::ostringstream os;
    os<<std::setfill('0')<<std::setw(4)<<y<<"-"<<std::setw(2)<<m<<"-"<<std::setw(2)<<d;
    return os.str();
}
static std::string y_doy_to_date(int y,int doy){
    int m=1; while (doy>mdays(y,m) && m<12){ doy-=mdays(y,m); ++m; }
    return ymd(y, m, std::max(1, std::min(doy, mdays(y,m))));
}
static std::string build_agro_text(int year, int tpdate_doy, 
                                    double nfert, const std::string& var_name) {
    const std::string first_day = ymd(year,1,1);   // GLUE requires fixed start date at Jan 1
    const std::string start_str = y_doy_to_date(year, tpdate_doy);

    assert(tpdate_doy < 335 && "Starting date should be before Nov 30"); // before Nov 30

    int y=year, m=0, d=0;
    { int yy; char dash; std::istringstream is(start_str); is>>yy>>dash>>m>>dash>>d; (void)yy; }

    std::ostringstream irr;
    auto push=[&](int yy,int mm,int dd){
        std::ostringstream os;
        os<<std::setfill('0')<<std::setw(4)<<yy<<"-"<<std::setw(2)<<mm<<"-"<<std::setw(2)<<dd;
        irr<<"        - "<<os.str()<<": {amount: 5.0, efficiency: 1.0}\n";
    };
    // Daily irrigation until Nov 30
    while (true){
        push(y,m,d);
        if (m==11 && d==30) break;
        if (++d > mdays(y,m)){ d=1; if (++m>12){ m=12; d=31; } }
    }

    std::ostringstream txt;
    txt<<"AgroManagement:\n";
    txt<<"- "<<first_day<<":\n";
    txt<<"    CropCalendar:\n";
    txt<<"        crop_name: rice\n";
    txt<<"        variety_name: "<< var_name <<"\n"; //260214: variety name given as argument
    txt<<"        crop_start_date: "<<start_str<<"\n";
    txt<<"        crop_start_type: emergence\n";
    txt<<"        crop_end_date:\n";
    txt<<"        crop_end_type: maturity\n";
    txt<<"        max_duration: 300\n";
    txt<<"    TimedEvents:\n";
    txt<<"    -   event_signal: apply_n\n"; // 260214: apply_npk -> apply_n 
    txt<<"        name: Timed N/P/K application table\n";
    txt<<"        comment: All fertilizer amounts in kg/ha\n";
    txt<<"        events_table:\n";
    txt<<"        - "<<start_str<<": {N_amount: "<<std::fixed<<std::setprecision(2)<<nfert
       <<", P_amount: 45., K_amount: 57., N_recovery: 0.8, P_recovery: 0.8, K_recovery: 0.8}\n";
    txt<<"    -   event_signal: irrigate\n";
    txt<<"        name: Continuous flooding irrigation\n";
    txt<<"        comment: Maintain standing water\n";
    txt<<"        events_table:\n"<<irr.str();
    txt<<"    StateEvents: null\n";
    return txt.str();
}

//=========================== Weather name mutation ====================//
static std::string make_wth_name(const std::string& sitecode, int year){
    std::string code = sitecode.substr(0, std::min<size_t>(4, sitecode.size()));
    int y3 = std::abs(year) % 1000;
    char buf[32]; std::snprintf(buf, sizeof(buf), "%s.%03d", code.c_str(), y3);
    return std::string(buf);
}

//===================== SimulationControl.csv write ====================//
static bool try_mkdir(const std::string& path) {
    int rc = ::mkdir(path.c_str(), 0755);
    if (rc == 0) return true;
    if (errno == EEXIST) return false;
    return false;
}
static void atomic_write_text(const std::string& final_path, const std::string& content) {
    std::ostringstream tp;
    tp << final_path << ".tmp." << ::getpid() << "." << std::rand();
    const std::string tmp = tp.str();
    { std::ofstream out(tmp, std::ios::out | std::ios::trunc); out << content; }
    ::rename(tmp.c_str(), final_path.c_str());
}
static void update_simulation_control_global(const std::string& node_dir,
                                             int glue_flag, int num_model_run) {
    const std::string data_dir = join_path(node_dir, "data");
    const std::string simctl   = join_path(data_dir, "SimulationControl.csv");
    const std::string lockdir  = join_path(data_dir, ".simctl.lock");

    if (glue_flag < 0 && num_model_run < 0) return;

    // simple inter-process lock
    if (!try_mkdir(lockdir)) return;

    int glue = (glue_flag     >= 0 ? glue_flag     : 4);
    int runs = (num_model_run >= 0 ? num_model_run : 1);

    if (is_file(simctl)) {
        std::ifstream fin(simctl);
        std::string line; std::getline(fin, line); // header
        while (std::getline(fin, line)) {
            auto pos = line.find(',');
            if (pos == std::string::npos) continue;
            std::string key = trim(line.substr(0,pos));
            std::string val = trim(line.substr(pos+1));
            int v = 0;
            if (key == "NumberOfModelRun" && num_model_run < 0 && to_int(val, v)) runs = v;
            if (key == "GLUEFlag"        && glue_flag     < 0 && to_int(val, v)) glue = v;
        }
    }

    std::ostringstream csv;
    csv << "Time,Value\n";
    csv << "NumberOfModelRun," << runs << "\n";
    csv << "GLUEFlag," << glue << "\n";

    atomic_write_text(simctl, csv.str());
    rm_rf(lockdir); // best-effort unlock
}

//====================== Hostname & node_dir resolution ===============//
static std::string node_shortname(){
    char buf[MPI_MAX_PROCESSOR_NAME]; int len=0;
    MPI_Get_processor_name(buf,&len);
    std::string h(buf,len);
    auto dot = h.find('.'); if (dot!=std::string::npos) h=h.substr(0,dot);
    return h;
}
static std::string replace_all(std::string s, const std::string& a, const std::string& b){
    size_t pos=0; while ((pos = s.find(a, pos)) != std::string::npos) {
        s.replace(pos, a.size(), b); pos += b.size();
    }
    return s;
}
static std::string resolve_node_dir_for_rank(std::string p){
    const std::string host = node_shortname();
    if (p.empty()) return join_path(join_path(kNodesBase, host), kGlueDir);
    p = replace_all(p, "{HOSTNAME}", host);
    p = replace_all(p, "{HOST}", host);
    const std::string needle = "/nodes/";
    size_t k = p.find(needle);
    if (k != std::string::npos){
        size_t a = k + needle.size();
        size_t b = p.find('/', a);
        if (b != std::string::npos){
            std::string cur = p.substr(a, b - a);
            if (cur != host && cur.find('{') == std::string::npos){
                p = p.substr(0, a) + host + p.substr(b);
            }
        }
    }
    return p;
}
static std::string detect_runs_dir(const std::string& sandbox) {
    const std::string new_runs = join_path(join_path(sandbox, "result"), "runs");
    const std::string old_runs = join_path(sandbox, "runs");
    if (is_dir(new_runs)) return new_runs;
    if (is_dir(old_runs)) return old_runs;
    return "";
}

//============================= Exec helper ===========================//
static int run_shell(const std::string& cmd){
    std::string full = "bash -lc \"" + cmd + "\"";
    return std::system(full.c_str());
}
// Timeout-aware shell runner.
// Returns the exit code, or -1 if the process was killed due to timeout.
static int run_shell_timeout(const std::string& cmd, int timeout_sec) {
    // Start child in a new process group so we can kill the whole tree
    // (Rscript may spawn child python processes)
    pid_t pid = ::fork();
    if (pid < 0) return -1; // fork failed

    if (pid == 0) {
        // ---- child ----
        ::setpgid(0, 0); // new process group, pgid == child pid
        ::execl("/bin/bash", "bash", "-lc", cmd.c_str(), (char*)nullptr);
        ::_exit(127);
    }

    // ---- parent ----
    const auto deadline = std::chrono::steady_clock::now()
                        + std::chrono::seconds(timeout_sec);

    while (true) {
        int status = 0;
        pid_t r = ::waitpid(pid, &status, WNOHANG);

        if (r == pid) {
            // child exited normally
            return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
        }
        if (r < 0) return -1; // waitpid error

        if (std::chrono::steady_clock::now() >= deadline) {
            // kill the entire process group (Rscript + any python children)
            ::killpg(pid, SIGKILL);
            ::waitpid(pid, nullptr, 0); // reap zombie
            return -1; // signal timeout to caller
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(500));
    }
}

//================================ CLI parsing ========================//
struct Args {
    std::string run_name;
    std::string input_path;
    std::string obs_file;
    std::string node_dir;  // base exec dir (per-rank resolved)
    int  glue_flag = 4;
    int  num_runs  = 2;
    bool glue_quiet = false;
    long long base_seed = 2025;

    // 260214: variety name & yaml file name
    std::string crop_name; // e.g. "rice"
    std::string var_name;  // e.g. "RICE_ODEA"
};
static void print_help(){
    std::cerr
      << "PE1014 (MPI + OpenMP)\n"
      << "Build:\n"
      << "  mpicxx -O2 -std=c++14 -fopenmp PE1014.cpp -o PE1014\n"
      << "Run:\n"
      << "  mpiexec -n <NP> --hostfile /path/hostfile \\\n"
      << "    ./PE1014 --run <name> --input <file> [--node-dir <path>] [--glue-quiet]\n"
      << "    [--root-file <name>][--glue-flag <int>] [--num-model-run <int>] [--seed <long long>]\n"
      << "Notes:\n"
      << "  --node-dir can include {HOSTNAME} or {HOST} and is resolved per-rank.\n";
}
static bool parse_args(int argc, char** argv, Args& A){
    if (argc<=1) { print_help(); return false; }
    for (int i=1; i<argc; ++i){
        std::string s = argv[i];
        auto need = [&](){
            if (i+1 >= argc) { print_help(); std::exit(2); }
            return std::string(argv[++i]);
        };
        if (s=="--help" || s=="-h"){ print_help(); return false; }
        else if (s=="--run" || s=="-r")        A.run_name   = need();
        else if (s=="--input" || s=="-i")      A.input_path = need();
        else if (s=="--obs-file")              A.obs_file   = need();
        
        else if (s=="--crop-name")             A.crop_name  = need();
        else if (s=="--var-name")              A.var_name   = need();

        else if (s=="--node-dir" || s=="-d")   A.node_dir   = need();
        else if (s=="--glue-flag")             A.glue_flag  = std::stoi(need());
        else if (s=="--num-runs")              A.num_runs   = std::stoi(need());
        else if (s=="--glue-quiet")            A.glue_quiet = true;
        else if (s=="--seed")                  A.base_seed  = std::stoll(need());
        else { std::cerr<<"Unknown arg: "<<s<<"\n"; print_help(); return false; }
    }
    if (A.run_name.empty() || A.input_path.empty()) { print_help(); return false; }
    return true;
}

//=============================== Row counting ========================//
static int count_data_rows(const std::string& tsv){
    std::ifstream fin(tsv);
    if(!fin) return 0;
    std::string line; if(!std::getline(fin, line)) return 0; // header
    int n=0; while(std::getline(fin, line)) ++n;
    return n;
}

//======================== Per-rank append guard ======================//
static std::mutex g_results_mutex;

//=============================== Per-task work =======================//
struct ReadyPayload {
    int task_id = -1;
    std::string label;    // "<SITE>_<YEAR>"
    std::string sandbox;  // absolute sandbox path
    std::string res_dir; // "IntegratedLikelihoodTreatment_4_1.txt"
};

static int simulate_task(const Args& A, int mpi_rank, int world_size, int task_id, ReadyPayload* out){
    (void)world_size; // not used here (kept to preserve signature)
    RowIn R{}; 
    if (!read_row_for_task(A.input_path, task_id, R)) return 1;

    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif

    // Sandbox: NODE_DIR/sandbox/r<rank>/t<tid>/
    const std::string sandbox = join_path(join_path(join_path(A.node_dir, "sandbox"),
                                            "r"+std::to_string(mpi_rank)),
                                            "t"+std::to_string(tid));
    if (is_dir(sandbox)) rm_rf(sandbox);
    mkdir_p(sandbox);

    auto symlink_safe = [&](const std::string& from, const std::string& to){
        if (!is_file(to) && !is_dir(to)){
            std::ostringstream c; c<<"ln -s '"<<from<<"' '"<<to<<"'";
            (void)run_shell(c.str());
        }
    };

    // Link static directories
    symlink_safe(join_path(A.node_dir, "common"), join_path(sandbox, "common"));
    symlink_safe(join_path(A.node_dir, "model"),  join_path(sandbox, "model"));
    symlink_safe(join_path(A.node_dir, "data"),   join_path(sandbox, "data"));

    // exec/ with thread-local copies
    const std::string exec_dir = join_path(sandbox, "exec");
    mkdir_p(exec_dir);
    mkdir_p(join_path(sandbox, "result"));

    symlink_safe(join_path(A.node_dir, "exec/weather"), join_path(exec_dir, "weather"));
    symlink_safe(join_path(A.node_dir, "exec/pcse"),    join_path(exec_dir, "pcse"));

    // 260214: copy crop parameter file (per-thread)
    {
        const std::string param_dir = join_path(A.node_dir, "exec/pcse/tests/WOFOST_crop_parameters");
        const std::string src = join_path(param_dir, A.crop_name + ".yaml");
        const std::string dst = join_path(exec_dir, A.crop_name + ".yaml");
        std::ostringstream c; c << "cp -f '" << src << "' '" << dst << "'";
        (void)run_shell(c.str());
    }
    symlink_safe(join_path(A.node_dir, "exec/pcse/tests/WOFOST_crop_parameters/crops.yaml"), join_path(exec_dir, "crops.yaml"));
    symlink_safe(join_path(A.node_dir, "exec/wofost_npk.site"), join_path(exec_dir, "wofost_npk.site"));
    symlink_safe(join_path(A.node_dir, "exec/wofost_npk.soil"), join_path(exec_dir, "wofost_npk.soil"));

    // Per-thread agro
    const std::string agro_name = "wofost_npk.agro";
    const std::string agro_path = join_path(exec_dir, agro_name);
    {
        const std::string tmp = agro_path + ".tmp";
        std::ofstream f(tmp);
        f << build_agro_text(R.year, R.tpdate, R.nfert, A.var_name);
        f.close();
        ::rename(tmp.c_str(), agro_path.c_str());
    }

    // Run script (per-thread)
    const std::string wth_name  = make_wth_name(R.sitecode, R.year);
    const std::string runsh_path = join_path(exec_dir, "run_pcse_once.sh");
    {
        const std::string tmp = runsh_path + ".tmp";
        std::ofstream f(tmp);
        //f << "rm -f ./weather/*.cache\n";
        f << "python3 ./pcse/tests/run_wofost_npk.py --data-dir . --wth-name " << wth_name
          << " --mode water --crop-name " << A.crop_name
          << " --var-name "  << A.var_name  << ""
          << " --mode water" << "\n";
        f.close();
        ::rename(tmp.c_str(), runsh_path.c_str());
        ::chmod(runsh_path.c_str(), 0755);
    }

    // Ensure clean result dir
    const std::string result_dir = join_path(sandbox, "result");
    if (is_dir(result_dir)) rm_rf(result_dir);
    mkdir_p(result_dir);

    // Invoke GLUE
    std::ostringstream cmd;
    cmd << "cd '" << sandbox << "' && "
        << "export GLUE_RANK=" << mpi_rank << " GLUE_TID=" << tid << " ; "
        << "export GLUE_BASE_SEED=" << A.base_seed << " ; "
        << "export OBS_FILE='" << A.obs_file << "' ; "
        << "export AGRO_FILE='" << agro_name << "' ; "
        << "export GLUE_SITE='" << R.sitecode << "' ; "
        << "export GLUE_YEAR="  << R.year     << " ; "
        
        << "export GLUE_CROP_NAME='" << A.crop_name << "' ; "
        << "export GLUE_VAR_NAME='"  << A.var_name  << "' ; "

        << "export LANG=C ; "
        << "export LC_ALL=C ; "

        << "";  // Stage 7: R worker call replaced by Python worker below

    // Stage 7 (req 2): the Python worker CLI must be provided and exist.
    const char* wcli = getenv("GLUE_WORKER_CLI");
    if (!wcli || !is_file(wcli)) {
        std::cerr << "[Wrapper] ERROR: GLUE_WORKER_CLI not set or file missing: "
                  << (wcli ? wcli : "(unset)") << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 3);
    }
    cmd << "python3 '" << wcli << "' "
        << "--run '"   << A.run_name   << "' "
        << "--input '" << A.input_path << "' "
        << "--node-dir '" << A.node_dir << "' "
        << "--task "   << task_id
        << " --rank "  << mpi_rank
        << " --thread "<< tid
        << " --crop-name '" << A.crop_name << "'"
        << " --var-name '"  << A.var_name  << "'"
        << " --serialization rcompat";
    
    if (A.glue_quiet) cmd << " --no-echo";
    // Stage 7 (req 1): timeout from GLUE_WORKER_TIMEOUT_SEC; unset / non-integer
    // / <= 0 falls back to the default 30 seconds.
    int worker_timeout = 30;
    if (const char* te = getenv("GLUE_WORKER_TIMEOUT_SEC")) {
        errno = 0; char* endp = nullptr;
        long v = strtol(te, &endp, 10);
        if (endp && endp != te && *endp == '\0' && errno == 0 && v > 0 && v <= 100000)
            worker_timeout = (int)v;
    }
    int code = run_shell_timeout(cmd.str(), worker_timeout);

    if (out) {
        out->task_id  = task_id;
        out->label    = R.sitecode + "_" + std::to_string(R.year);
        out->sandbox  = sandbox;
        out->res_dir  = (code == 0) ? result_dir : "";
        // txt file name will be appended by the master
        // empty signals failure
    }
    return 0;
}

//=========================== Likelihood parsers ======================//
static std::vector<std::string> parse_csv_line(const std::string& line) {
    std::vector<std::string> out; std::string cur; bool inq=false;
    for (size_t i=0;i<line.size();++i){
        char c=line[i];
        if (inq) {
            if (c=='"'){
                if (i+1<line.size() && line[i+1]=='"'){ cur.push_back('"'); ++i; }
                else inq=false;
            } else cur.push_back(c);
        } else {
            if (c=='"') inq=true;
            else if (c==','){ out.push_back(cur); cur.clear(); }
            else cur.push_back(c);
        }
    }
    out.push_back(cur);
    return out;
}

// =============================== Tracking MAP ========================//
static inline std::string trim_copy(std::string s){
    auto notsp = [](unsigned char c){ return !std::isspace(c); };
    s.erase(s.begin(), std::find_if(s.begin(), s.end(), notsp));
    s.erase(std::find_if(s.rbegin(), s.rend(), notsp).base(), s.end());
    return s;
}
// Split on {comma, space, tab} but keep text inside "..."
static std::vector<std::string> split_quoted_ws_csv(std::string s) {
    if (!s.empty() && s.back()=='\r') s.pop_back();          // handle CRLF
    std::vector<std::string> out;
    std::string cur;
    bool inq = false;

    auto is_delim = [](char c){ return c==',' || c==' ' || c=='\t'; };

    for (size_t i=0; i<s.size(); ++i) {
        char c = s[i];
        if (c == '"') { inq = !inq; continue; }              // drop quotes, flip state
        if (!inq && is_delim(c)) {
            if (!cur.empty()) { out.push_back(cur); cur.clear(); }
            // collapse consecutive delimiters
            while (i+1 < s.size() && is_delim(s[i+1])) ++i;
        } else {
            cur.push_back(c);
        }
    }
    if (!cur.empty()) out.push_back(cur);
    return out;
}

// Parameter storage
struct ParamSets {
    std::vector<std::string> names;            // e.g. TSUM1, TSUM2, DLO, DLC
    std::vector<std::vector<double>> rows;     // rows[j] = parameter-set j values (same order as names)
};
static bool read_real_random_sets(const std::string& filepath, ParamSets& out)
{
    out.names.clear();
    out.rows.clear();

    std::ifstream fin(filepath);
    if (!fin) return false;
    fin.imbue(std::locale::classic());

    std::string line;

    // header
    if (!std::getline(fin, line)) return false;
    if (line.empty()) return false;

    {
        // header is tab-delimited
        std::stringstream ss(line);
        std::string name;
        while (std::getline(ss, name, '\t')) {
            if (!name.empty() && name.back() == '\r') name.pop_back();
            out.names.push_back(name);
        }
    }

    const size_t P = out.names.size();
    if (P == 0) return false;

    // data rows (tab-delimited)
    while (std::getline(fin, line)) {
        if (line.empty()) continue;

        std::stringstream ss(line);
        std::vector<double> vals;
        vals.reserve(P);

        for (size_t k = 0; k < P; ++k) {
            std::string tok;
            if (!std::getline(ss, tok, '\t')) return false;
            if (!tok.empty() && tok.back() == '\r') tok.pop_back();
            vals.push_back(std::stod(tok));
        }

        out.rows.push_back(std::move(vals));
    }

    return !out.rows.empty();
}

// IntegratedCombinedLikelihood (ICL) parsers
struct ICLData {
    std::vector<double> icl_values;
    int use = -1;

    void clear() {
        icl_values.clear();
    }

    size_t size() const {
        return icl_values.size();
    }
};
static bool read_icl_file(const std::string& filepath, ICLData& out)
{
    out.icl_values.clear();

    std::ifstream fin(filepath);
    if (!fin) return false;
    fin.imbue(std::locale::classic());

    std::string line;

    // First line is a header in your example; skip it if present.
    if (!std::getline(fin, line)) return false;

    while (std::getline(fin, line)) {
        double icl = 0.0;
        bool ok = false;

        // whitespace-separated: scan all numbers; last one is ICL
        std::istringstream iss(line);
        double v;
        while (iss >> v) {
            icl = v;
            ok = true;
        }
        if (ok) out.icl_values.push_back(icl);
    }
    return !out.icl_values.empty();
}
// Simple struct for final output
struct FinalRow {
    int run_idx;
    double prob;
};

//=============================== record transitions ==========================//
struct FailedTaskEntry {
    int  task_id;
    int  rank;
    int  thread;
    std::string label;
    std::string reason;  // "TIMEOUT", "FAILED", "MAX_RETRIES"
};

inline const char* phase_name(ThreadPhase p) {
  switch (p){
    case ThreadPhase::Idle: return "Idle";
    case ThreadPhase::Requested: return "Requested";
    case ThreadPhase::Assigned: return "Assigned";
    case ThreadPhase::Running: return "Running";
    case ThreadPhase::ResultReadySent: return "ResultReadySent";
    case ThreadPhase::NoMoreSent: return "NoMoreSent";
    case ThreadPhase::NoMoreAcked: return "NoMoreAcked";
    case ThreadPhase::Terminated: return "Terminated";
    default: return "Unknown";
  }
}

void trace_event_send(int dest, int tid, int tag, int bytes, int task_id, std::string note){
  std::lock_guard<std::mutex> lk(g_trace_mtx);
  if (dest >= 0 && dest < (int)g_rank.size() && tid >= 0 && tid < (int)g_rank[dest].th.size()){
    g_rank[dest].th[tid].hist.push_back({MPI_Wtime(), IoDir::Send, tag, dest, bytes, task_id, tid, std::move(note)});
  }
}

void trace_event_recv(int src, int tid, int tag, int bytes, int task_id, std::string note){
  std::lock_guard<std::mutex> lk(g_trace_mtx);
  if (src >= 0 && src < (int)g_rank.size() && tid >= 0 && tid < (int)g_rank[src].th.size()){
    g_rank[src].th[tid].hist.push_back({MPI_Wtime(), IoDir::Recv, tag, src, bytes, task_id, tid, std::move(note)});
  }
}

void mark_phase(int r, int tid, ThreadPhase p){
  std::lock_guard<std::mutex> lk(g_trace_mtx);
  if (r >= 0 && r < (int)g_rank.size() && tid >= 0 && tid < (int)g_rank[r].th.size())
    g_rank[r].th[tid].phase = p;
}

