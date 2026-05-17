#include "pcse_header.h"
//#define DEBUG

int main(int argc, char** argv){

    /*****************************************************/
    // 1. MPI initialization and master-worker handshake 
    /*****************************************************/

    // available threads
    int provided = 0;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_SERIALIZED, &provided);
    if (provided < MPI_THREAD_SERIALIZED) { MPI_Abort(MPI_COMM_WORLD, 1); }
    
    // global rank (processor idx) / size (total processors)
    int world_rank=0, world_size=1;
    MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);

    // master-side argparse
    Args A;
    if (world_rank==0){
        if (!parse_args(argc, argv, A)) { 
            MPI_Abort(MPI_COMM_WORLD, 2); 
        }
    }
    auto pack = [&](const Args& a){
        std::ostringstream s;
        s << a.run_name   << "\n"
          << a.input_path << "\n"
          << a.obs_file   << "\n"
          << a.node_dir   << "\n"

          << a.crop_name   << "\n"
          << a.var_name    << "\n"

          << (a.glue_quiet?1:0) << "\n"
          << a.glue_flag  << "\n"
          << a.num_runs   << "\n"
          << a.base_seed  << "\n";
        return s.str();
    };

    std::string packed;
    if (world_rank==0) packed = pack(A);

    // broadcast packed args
    int L = (world_rank==0? (int)packed.size():0);
    MPI_Bcast(&L, 1, MPI_INT, 0, MPI_COMM_WORLD);

    std::vector<char> buf(L+1,0);
    if (world_rank==0) std::memcpy(buf.data(), packed.data(), L);
    MPI_Bcast(buf.data(), L, MPI_CHAR, 0, MPI_COMM_WORLD);

    std::set<std::string> hosts;
    std::vector<char> all(MPI_MAX_PROCESSOR_NAME * world_size, 0);

    // All ranks contribute their hostnames
    char my[MPI_MAX_PROCESSOR_NAME] = {0}; int len = 0;
    MPI_Get_processor_name(my, &len);
    MPI_Allgather(my, MPI_MAX_PROCESSOR_NAME, MPI_CHAR,
                  all.data(), MPI_MAX_PROCESSOR_NAME, MPI_CHAR,
                  MPI_COMM_WORLD);

    // receive args on workers and collect hostnames
    if (world_rank!=0){
        std::istringstream is(std::string(buf.data(), L));
        std::string tmp;
        std::getline(is, A.run_name);
        std::getline(is, A.input_path);
        std::getline(is, A.obs_file);
        std::getline(is, A.node_dir);
        std::getline(is, A.crop_name);
        std::getline(is, A.var_name);

        std::getline(is, tmp); A.glue_quiet = (std::stoi(tmp)!=0);
        std::getline(is, tmp); A.glue_flag  = std::stoi(tmp);
        std::getline(is, tmp); A.num_runs   = std::stoi(tmp);
        std::getline(is, tmp); A.base_seed  = std::stoll(tmp);

    } else {
        for (int r = 0; r < world_size; ++r){
            std::string h(&all[r * MPI_MAX_PROCESSOR_NAME]);
            if(!h.empty()){
                auto dot = h.find('.'); if (dot != std::string::npos) h = h.substr(0, dot);
                hosts.insert(h);
            }
        }
    }

    #ifdef DEBUG
        std::cout << "[Wrapper] MPI initialized" << std::endl;
    #endif

    /*****************************************************/
    // 2. Update simulationControl and resolve paths 
    /*****************************************************/

    // resolve per-rank node_dir and write SimulationControl.csv fields once per node
    A.node_dir = resolve_node_dir_for_rank(A.node_dir);

    // Only ranks on hosts with a deployed node_dir may run simulations.
    const bool can_simulate =
        (world_rank != 0) &&
        is_dir(A.node_dir) &&
        is_dir(join_path(A.node_dir, "exec")) &&
        is_dir(join_path(A.node_dir, "exec/pcse"));

    // node_dir/data update
    if (can_simulate) {
        assert(is_file(A.obs_file) && "[Wrapper] Observation file not found.");
    }
    update_simulation_control_global(A.node_dir, A.glue_flag, A.num_runs);
    
    #ifdef DEBUG
        std::cout << "[Wrapper] Updated SimulationControl" << std::endl;
    #endif
    MPI_Barrier(MPI_COMM_WORLD);

    #ifdef DEBUG
        std::cout << "[Wrapper] Result dir cleaned" << std::endl;
    #endif

    /*****************************************************/
    // 3. Worker loop
    /*****************************************************/

    // --- plan OpenMP team size per worker rank (cap by #input rows) ---
    int planned_threads = 0;

    // Log for failed runs
    std::vector<FailedTaskEntry> failed_log;
    std::atomic<int> completed_rows{0};
    const int total_rows = count_data_rows(A.input_path);

    if (can_simulate) {
        #ifdef _OPENMP
            planned_threads = std::max(1, std::min(total_rows, omp_get_max_threads()));
            omp_set_num_threads(planned_threads);  // <-- applies to the next parallel region
        #else
            planned_threads = 1;
        #endif
    }

    // pull-based protocol:
    // worker request assignment, master responds with task
    #pragma omp parallel 
    {
        if (can_simulate) {
            int tid =
            #ifdef _OPENMP
                omp_get_thread_num();
            #else
                -1;
            #endif
            assert(tid >= 0 && "Worker threads must have tid >= 0");

            // Do NOT remove the parentheses as they are for the mutex
            bool terminate = false;
            while ((!terminate)) {
                // 1) request work (thread-specific tag via payload 'tid')
                {
                    std::lock_guard<std::mutex> lk(g_mpi_mtx);
                    MPI_Send(&tid, 1, MPI_INT, 0, TAG_TASK_REQ, MPI_COMM_WORLD);
                    trace_event_send(0, tid, TAG_TASK_REQ, sizeof(int), -1, "task_req");
                    //std::cout << "[Worker " << world_rank << " Thread " << tid << "] Requested task" << std::endl;
                }

                // 2) receive either an assignment or a per-thread NO_MORE (strict mailbox)
                int task_id = -1;
                for (;;) {
                    bool got = false;
                    {
                        std::lock_guard<std::mutex> lk(g_mpi_mtx);
                        int flag = 0;
                        MPI_Status st;

                        // Prefer NO_MORE so shutdown is not delayed
                        MPI_Iprobe(0, TAG_NO_MORE_TASKS + tid, MPI_COMM_WORLD, &flag, &st);
                        if (flag) {
                            MPI_Recv(nullptr, 0, MPI_BYTE, 0, TAG_NO_MORE_TASKS + tid,
                                    MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                            trace_event_recv(0, tid, TAG_NO_MORE_TASKS + tid, 0, -1, "no_more");
                            mark_phase(world_rank, tid, ThreadPhase::Terminated);

                            terminate = true;
                            got = true;
                        } else {
                            MPI_Iprobe(0, TAG_TASK_ASSIGN + tid, MPI_COMM_WORLD, &flag, &st);
                            if (flag) {
                                MPI_Recv(&task_id, 1, MPI_INT, 0, TAG_TASK_ASSIGN + tid,
                                        MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                                /*
                                #ifdef DEBUG
                                    std::cout << "[Worker " << world_rank << " Thread " << tid
                                            << "] Assigned task " << task_id << std::endl;
                                #endif
                                */
                                trace_event_recv(0, tid, TAG_TASK_ASSIGN + tid, sizeof(int), task_id, "assign");
                                mark_phase(world_rank, tid, ThreadPhase::Assigned);
                                got = true;
                            }
                        }
                    }
                    if (got) break;
                    std::this_thread::sleep_for(std::chrono::milliseconds(1));
                }
                if (terminate) break;
                
                // 3) run the task (each thread executes independently)
                ReadyPayload ready{};
                simulate_task(A, world_rank, world_size, task_id, &ready);
                {
                    int done = ++completed_rows;  // atomic increment, returns new value
                    std::lock_guard<std::mutex> lk(g_mpi_mtx);
                    std::cout << "Progress: " << done << "/" << total_rows
                            << " (" << (100 * done / total_rows) << "%)"
                            << std::endl;
                }

                // 4) signal result ready (master will harvest; fixed results path uses rank/tid)
                {
                    std::lock_guard<std::mutex> lk(g_mpi_mtx);
                    MPI_Send(&ready.task_id, 1, MPI_INT, 0, TAG_RESULT_READY + tid, MPI_COMM_WORLD);
                    MPI_Send(&tid,           1, MPI_INT, 0, TAG_RESULT_READY + tid, MPI_COMM_WORLD);
                    mpi_send_string(0, TAG_RESULT_READY + tid, ready.label);
                    mpi_send_string(0, TAG_RESULT_READY + tid, ready.res_dir); // result directory in sandbox
                }

                // loop continues, requesting more work
            } // while(!terminate)
        }
    } // #pragma omp parallel

    #ifdef DEBUG     
        std::cout << "[Wrapper] Worker loop finished" << std::endl;
    #endif

    // worker finished
    if (world_rank != 0){
        MPI_Finalize();
        return 0;
    }

    /*****************************************************/
    // 3. Blocking harvest on master
    /*****************************************************/

    // clear result dir
    const std::string host = node_shortname();
    const std::string archive_run_dir = join_path("../result_archive", A.run_name);
    mkdir_p(archive_run_dir);

    // Prepare task queue [0..total-1]
    // Count tasks
    const int total = count_data_rows(A.input_path);
    std::vector<int> use_by_task((size_t)total, -1);

    std::queue<int> pending;
    for (int t = 0; t < total; ++t) pending.push(t);

    // ---- Initialize per-task storage
    std::vector<ParamSets> params_by_task((size_t)total);
    std::vector<uint8_t>   params_has((size_t)total, 0);

    std::vector<ICLData>   icl_by_task((size_t)total);
    std::vector<uint8_t>   icl_has((size_t)total, 0);

    // Track threads that actually requested work (no pre-announces)
    auto mkkey = [](int r, int t)->uint64_t {
        return (uint64_t(uint32_t(r)) << 32) | uint32_t(t);
    };
    std::set<uint64_t> active;
    std::set<uint64_t> inflight;
    
    // assign & harvest loop
    while (!pending.empty() || !inflight.empty() || !active.empty()) {
        MPI_Status st;
        int flag = 0;

        MPI_Iprobe(MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &flag, &st);
        if (!flag) {
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
            continue;
        }
        int rank_id = st.MPI_SOURCE;
        int thread_id = -1;
        
        // when receiving a request:
        if (st.MPI_TAG == TAG_TASK_REQ) {    
            MPI_Recv(&thread_id, 1, MPI_INT, rank_id, TAG_TASK_REQ, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            active.insert(mkkey(rank_id, thread_id));
            
            trace_event_recv(rank_id, thread_id, TAG_TASK_REQ, sizeof(int), -1, "task_req");
            mark_phase(rank_id, thread_id, ThreadPhase::Requested);

            if (pending.empty()){
            MPI_Send(nullptr, 0, MPI_BYTE, rank_id, TAG_NO_MORE_TASKS + thread_id, MPI_COMM_WORLD);    
            
            trace_event_send(rank_id, thread_id, TAG_NO_MORE_TASKS + thread_id, 0, -1, "no_more");
            mark_phase(rank_id, thread_id, ThreadPhase::NoMoreSent);
            active.erase(mkkey(rank_id, thread_id));
            } 
            else {
            const int task_id = pending.front(); 
            pending.pop();

            MPI_Send(&task_id, 1, MPI_INT, rank_id, TAG_TASK_ASSIGN + thread_id, MPI_COMM_WORLD);
            trace_event_send(rank_id, thread_id, TAG_TASK_ASSIGN + thread_id, sizeof(int), task_id, "assign");
            mark_phase(rank_id, thread_id, ThreadPhase::Assigned);
            inflight.insert(mkkey(rank_id, thread_id));
            }
        }

        // handle ready results (unchanged; still single TAG_RESULT_READY)
        else if (st.MPI_TAG >= TAG_RESULT_READY && st.MPI_TAG < TAG_NO_MORE_TASKS) {
            const int rank_id       = st.MPI_SOURCE;
            const int status_tag    = st.MPI_TAG;                // supports per-thread tags
            const int thread_id     = (status_tag - TAG_RESULT_READY);  // valid if you use TAG_RESULT_READY + th
            
            int task_id = 0;
            int echoed_th = -1;

            if (thread_id < 0) {
                // should never happen if tags are correct
                std::cerr << "[Wrapper] ERROR: invalid result tag " << status_tag << "\n";
                std::exit(1);
            }

            // Receive header ints strictly from the probed tag
            MPI_Recv(&task_id,   1, MPI_INT, rank_id, status_tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Recv(&echoed_th, 1, MPI_INT, rank_id, status_tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            assert(echoed_th == thread_id && "Mismatched echoed thread id");
            inflight.erase(mkkey(rank_id, echoed_th));

            // Receive strings (new: result_dir sent by worker)
            std::string label      = mpi_recv_string(rank_id, status_tag);
            std::string result_dir = mpi_recv_string(rank_id, status_tag);

            // If run fails or hangs
            if (result_dir.empty()) {
                // Worker signals failure or timeout for this task
                std::cerr << "[Wrapper] Task " << task_id
                        << " failed/timed-out on rank " << rank_id
                        << " thread " << echoed_th << ". Requeueing.\n";
                inflight.erase(mkkey(rank_id, echoed_th));
                pending.push(task_id); // requeue

                // Record the failure
                failed_log.push_back({
                    task_id, rank_id, echoed_th,
                    label,
                    "REQUEUED"
                });
                continue;              // skip all file reading below
            }

            // Retrieve parameter values
            const std::string rr_name = "RealRandomSets_" + std::to_string(A.glue_flag) + ".txt";
            const std::string rr_path = join_path(result_dir, rr_name);

            if (read_real_random_sets(rr_path, params_by_task[task_id])) {
                params_has[task_id] = 1;
            }

            // Store per-rank ICL data
            const std::string like_name = "IntegratedLikelihoodTreatment_4_1.txt";
            const std::string full_path = join_path(result_dir, like_name);

            if (read_icl_file(full_path, icl_by_task[task_id])) {
                icl_has[task_id] = 1;
            } else {
                std::cerr << "[Wrapper] WARNING: Failed to read ICL file for task_id=" << task_id
                            << " at path: " << full_path << "\n";
            }

            // trace/status
            trace_event_recv(rank_id, echoed_th, status_tag,
                            sizeof(int) + sizeof(int) + (int)label.size() + (int)full_path.size(),
                            task_id, "result_ready:" + label);
            mark_phase(rank_id, echoed_th, ThreadPhase::Running);
            
            // Retrieve 'use' value from input row
            RowIn Rin{};
            if (!read_row_for_task(A.input_path, task_id, Rin)) {
                std::cerr << "[Wrapper] ERROR: cannot read input row for task_id=" << task_id << "\n";
                std::exit(1);
            }
            use_by_task[task_id] = Rin.use;

        } else {
            std::cerr << "[Wrapper] ERROR: unexpected tag=" << st.MPI_TAG
                    << " from rank=" << st.MPI_SOURCE << "\n";
            MPI_Abort(MPI_COMM_WORLD, 3);
        }
    }
    #ifdef DEBUG     
        std::cout << "[Wrapper] Result harvested from workers" << std::endl;
    #endif

    /*****************************************************/
    // 4. Write output files (still on master)
    /*****************************************************/

    // Failure log
    const std::string fail_log_path = join_path(archive_run_dir, "FailedTasks.log");
    std::ofstream flog(fail_log_path);
    flog.imbue(std::locale::classic());

    flog << "task_id,rank,thread,label,reason\n";
    if (failed_log.empty()) {
        flog << "# No failed or hung tasks.\n";
    } else {
        for (const auto& e : failed_log) {
            flog << e.task_id   << ","
                << e.rank      << ","
                << e.thread    << ","
                << e.label     << ","
                << e.reason    << "\n";
        }
    }
    flog.close();

    // Summary to stdout
    if (!failed_log.empty()) {
        // count only final failures, not intermediate requeues
        int final_failures = 0;
        for (const auto& e : failed_log)
            if (e.reason == "MAX_RETRIES_EXCEEDED") ++final_failures;

        std::cerr << "[Wrapper] " << failed_log.size()
                << " failure events logged ("
                << final_failures << " permanent) -> "
                << fail_log_path << "\n";
    } else {
        std::cerr << "[Wrapper] All tasks completed successfully.\n";
    }

    // Write full ICL matrix
    std::string icl_matrix_path = join_path(archive_run_dir, "ICL_Matrix.csv");
    std::ofstream fout_matrix(icl_matrix_path);
    fout_matrix.imbue(std::locale::classic());

    // Build the exact task list used in the original (same filtering, same order).
    std::vector<int> tasks;
    tasks.reserve((size_t)total);
    for (int task_id = 0; task_id < total; ++task_id) {
        if (!icl_has[(size_t)task_id]) continue;
        tasks.push_back(task_id);
    }

    // Header: Run_id,Task_<id>,Task_<id>,...
    fout_matrix << "Run_idx\\task_idx";
    for (int task_id : tasks) {
        fout_matrix << "," << task_id;
    }
    fout_matrix << "\n";

    // Rows: one row per run (transpose)
    for (size_t j = 0; j < (size_t)A.num_runs; ++j) {
        fout_matrix << j;

        for (int task_id : tasks) {
            const auto& vec = icl_by_task[(size_t)task_id].icl_values;
            if (j < vec.size()) fout_matrix << "," << vec[j];
            else                fout_matrix << ","; // missing -> empty
        }
        fout_matrix << "\n";
    }
    fout_matrix.close();

    // ---- Combine ICL across all tasks per parameter set (log-scale sum)
    std::vector<double> combined_log_icl((size_t)A.num_runs, 0.0);
    std::vector<int>    used_tasks((size_t)A.num_runs, 0);

    for (int task_id = 0; task_id < total; ++task_id) {
        if (!icl_has[(size_t)task_id]) continue;

        const auto& v = icl_by_task[(size_t)task_id].icl_values;

        // Expect one ICL per parameter set (run). If shorter, sum what exists.
        const size_t K = std::min(v.size(), combined_log_icl.size());
        for (size_t j = 0; j < K; ++j) {
            combined_log_icl[j] += v[j];
            used_tasks[j] += 1;
        }
    }

    // Compute probability from 1D vector of combined_log_icl
    // 1) find maximum log value (for stability)
    double max_log = combined_log_icl[0];
    for (size_t i = 1; i < combined_log_icl.size(); ++i)
        if (combined_log_icl[i] > max_log)
            max_log = combined_log_icl[i];

    // 2) exponentiate shifted values and accumulate sum
    std::vector<double> likelihood((size_t)combined_log_icl.size(), 0.0);
    double sum_exp = 0.0;

    for (size_t i = 0; i < combined_log_icl.size(); ++i) {
        likelihood[i] = std::exp(combined_log_icl[i] - max_log);
        sum_exp += likelihood[i];
    }

    // 3) normalize
    if (sum_exp > 0.0) {
        for (size_t i = 0; i < likelihood.size(); ++i)
            likelihood[i] /= sum_exp;
    }

    // Final output
    // ---- Collect (task_id, run_index, probability)
    std::vector<FinalRow> final_rows;

    int ref_task = -1;
    for (int t = 0; t < total; ++t) {
        if (params_has[t] && use_by_task[t] >= 0) {
            ref_task = t;
            break;
        }
    }
    if (ref_task >= 0) {
        const auto& ps = params_by_task[ref_task];
        const size_t K = std::min(ps.rows.size(), likelihood.size());

        for (size_t j = 0; j < K; ++j) {
            final_rows.push_back({ (int)j, likelihood[j] });
        }
    }
    // ---- Sort by descending probability
    std::sort(final_rows.begin(), final_rows.end(),
            [](const FinalRow& a, const FinalRow& b) {
                return a.prob > b.prob;
            });

    // ---- Write to CSV in current execution path
    std::string final_output_path = join_path(archive_run_dir, "FinalProbabilityParameters.csv");
    std::ofstream fout(final_output_path);
    fout.imbue(std::locale::classic());

    // Header
    fout << "Run_idx,Probability";
    if (!final_rows.empty() && ref_task >= 0) {
        const auto& names = params_by_task[ref_task].names;
        for (const auto& n : names)
            fout << "," << n;
    }
    fout << "\n";

    // Rows
    for (const auto& r : final_rows) {
        const auto& ps = params_by_task[ref_task];            
        const auto& rowvals = ps.rows[r.run_idx];

        fout << r.run_idx << "," << r.prob;
        for (double v : rowvals)
            fout << "," << v;
        fout << "\n";
    }

    fout.close();
    MPI_Finalize();

    #ifdef DEBUG
        std::cout << "[Wrapper] Wrote output files. Terminating..." << std::endl;
    #endif
    return 0;
}
