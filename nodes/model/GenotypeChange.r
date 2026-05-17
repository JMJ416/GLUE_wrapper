# GenotypeChange.r — WOFOST version (edits rice.yaml)
# Edits provided param names
# Prints: one line per changed parameter
# No backup for increased speed

GenotypeChange <- function(DIR_EXEC, param_values,
                           crop_name = "rice", variety_name) {
  
  # helper
  # ---- find & update by key anywhere (unique leaf keys assumed) ----
  update_by_key <- function(node, key_up, new_val, path = character()) {
    if (!is.list(node)) return(list(node = node, hit = FALSE, hit_path = NULL))
    
    nms <- names(node)
    if (!is.null(nms)) {
      for (nm in nms) {
        nm_up <- toupper(nm)
        
        # direct hit: node[[nm]] is expected to be a sequence, change its first element
        if (nm_up == key_up) {
          v <- node[[nm]]
          if (is.list(v) && length(v) >= 1L) {
            old_val <- v[[1]]
            v[[1]] <- new_val
            node[[nm]] <- v
            return(list(node = node, hit = TRUE, hit_path = c(path, nm), old = old_val))
          }
        }
        
        # recurse into children
        child <- node[[nm]]
        if (is.list(child)) {
          res <- update_by_key(child, key_up, new_val, c(path, nm))
          if (isTRUE(res$hit)) {
            node[[nm]] <- res$node
            return(list(node = node, hit = TRUE, hit_path = res$hit_path, old = res$old))
          }
        }
      }
    }
    
    # also handle unnamed lists (arrays)
    for (i in seq_along(node)) {
      child <- node[[i]]
      if (is.list(child)) {
        res <- update_by_key(child, key_up, new_val, c(path, paste0("[", i, "]")))
        if (isTRUE(res$hit)) {
          node[[i]] <- res$node
          return(list(node = node, hit = TRUE, hit_path = res$hit_path, old = res$old))
        }
      }
    }
    
    list(node = node, hit = FALSE, hit_path = NULL)
  }
  
  crop_path <- file.path(DIR_EXEC, paste0(crop_name, ".yaml"))
  
  # Load YAML into memory and update
  y <- yaml::yaml.load_file(crop_path)
  v <- y$CropParameters$Varieties[[variety_name]]
  changed <- list()
  
  # Canonical keys we allow to change
  target_keys <- toupper(trimws(names(param_values)))
  
  # Case-insensitive lookup for provided values
  lut <- setNames(as.numeric(param_values), toupper(trimws(names(param_values))))

  for (k in target_keys) {
    new_val <- as.numeric(lut[[k]])
    res <- update_by_key(v, k, new_val)
    v <- res$node
    if (isTRUE(res$hit)) {
      changed[[k]] <- list(
        old = res$old, new = new_val,
        path = paste0("CropParameters/Varieties/", variety_name, "/", paste(res$hit_path, collapse="/"))
      )
    }
  }
  
  y$CropParameters$Varieties[[variety_name]] <- v
  
  # Yaml Write back
  yaml::write_yaml(y, crop_path)
  invisible(list(path = crop_path, changed = changed))
}
