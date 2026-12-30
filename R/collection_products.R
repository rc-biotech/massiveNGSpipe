# Registry of collection products and one cached driver.
#
# A collection product is a file (or directory) derived from an organism collection
# (all_samples-<Organism>) and its stored inputs. Each product is registered once with
#   id, version, inputs(ctx) -> files, outputs(ctx) -> files, builder(ctx, outputs),
#   optional per-study cache directory, enabled(ctx) predicate, depends (ids built first).
# collection_products_update() builds the context of a collection and, for every enabled product,
# compares version + parameters + input sizes/mtimes with a small manifest next to the first
# output. Only stale products are rebuilt: the builder writes to temporary paths in the output
# directory, which are renamed over the outputs afterwards (atomic per file). One lock per product.
# dry_run = TRUE only reports what is stale.
#
# Content fingerprints (Håkon 2026-12-10): shared tables that the pipeline rewrites all the time
# (FINAL_LIST.csv, metadata_done_samples_extended_qc.csv) can be declared with content(ctx) ->
# list(list(path, key_col, keys, cols)). The build records a digest of the rows key_col %in% keys over
# cols. When such a file's size/mtime changed, the digest is recomputed (only then); unchanged ->
# the product stays fresh and its manifest is re-stamped with the new size/mtime (so readers, e.g. the
# RiboCrypt app, are back on the size/mtime fast path). The digest is the same as RiboCrypt's
# rc_product_content_digest() (same manifest field `content`; golden values in both test suites).
#
# The products read by the RiboCrypt app are registered in collection_products_app.R; builders that
# live outside the package can be added at runtime with collection_product_register().

collection_products_env <- new.env(parent = emptyenv())
collection_products_env$registry <- list()

#' Register a collection product
#'
#' Adds (or with \code{overwrite = TRUE} replaces) a product in the collection product registry used
#' by \code{\link{collection_products_update}}. Builders outside massiveNGSpipe call this at runtime,
#' for example from a file sourced before collection processing.
#' @param id character, unique product id (letters, digits, \code{_ . -})
#' @param builder function(ctx, outputs): writes every path in \code{outputs} (temporary paths in the
#'   output directories, same order and names as \code{outputs(ctx)}). The return value is ignored.
#' @param outputs function(ctx) -> named or unnamed character, output files or directories.
#'   Relative paths are relative to the collection directory (\code{ctx$dir}, or \code{ctx$out_dir}).
#' @param inputs function(ctx) -> character, input files whose size and modification time decide
#'   staleness. Missing files are recorded as missing (a file that appears later makes the product stale).
#' @param version integer or character, bump when the builder's output definition changes
#' @param params function(ctx) -> list, parameters that also decide staleness (e.g. option values)
#' @param enabled function(ctx) -> logical, products returning FALSE are skipped (reported as disabled)
#' @param content function(ctx) -> list of list(path, key_col, keys, cols): input tables of which the
#'   product uses only the rows \code{key_col \%in\% keys} and the columns \code{cols}. A rewrite of such a
#'   file that leaves those rows unchanged does not make the product stale (each path must also be in
#'   \code{inputs})
#' @param cache_dir character or NULL, per-study cache directory (relative to the collection directory)
#'   passed to the builder as \code{ctx$cache_dir}
#' @param depends character, ids of products whose outputs are inputs of this one (run first)
#' @param group character, products are run by group; \code{"app"} is the default group of
#'   \code{collection_products_update()}
#' @param description character, one line for listings
#' @param overwrite logical, replace an existing registration with the same id
#' @param skip function(ctx) -> character(1), reason why the product cannot be made for this collection ("" when it can),
#'   checked before the inputs. A builder that finds out later stops with a condition of class
#'   \code{"collection_product_skip"}. Both give status "skipped"; existing outputs are kept.
#' @param estimate function(ctx, old, sig) -> numeric(1) or NULL, expected seconds of a build (shown by a dry run);
#'   \code{old} is the manifest of the last build (or NULL), \code{sig} the current signature
#' @param status_file character or NULL, small JSON (relative to the collection directory) with status and reason, written
#'   when the product is skipped or fails and removed when it is built
#' @param strict_inputs logical, TRUE: a build whose inputs changed meanwhile is not published. FALSE: it is published with
#'   the signature from before the build, so the next run rebuilds it.
#' @param small_collections logical, TRUE: \code{collection_products_make()} also builds it for collections of at most 10 libraries
#' @return the id, invisibly
#' @export
collection_product_register <- function(id, builder, outputs, inputs = function(ctx) character(),
                                        version = 1L, params = function(ctx) list(),
                                        enabled = function(ctx) TRUE, cache_dir = NULL,
                                        depends = character(), group = "app", description = "",
                                        overwrite = FALSE, content = function(ctx) list(), skip = function(ctx) "",
                                        estimate = NULL, status_file = NULL, strict_inputs = TRUE,
                                        small_collections = FALSE) {
  stopifnot(is.character(id), length(id) == 1L, grepl("^[A-Za-z0-9_.-]+$", id),
            is.function(builder), is.function(outputs), is.function(inputs), is.function(params),
            is.function(enabled), is.function(content), is.function(skip), length(version) == 1L, is.character(depends), is.character(group))
  if (!overwrite && !is.null(collection_products_env$registry[[id]]))
    stop("Collection product already registered: ", id, " (use overwrite = TRUE)")
  collection_products_env$registry[[id]] <- list(id = id, builder = builder, outputs = outputs, inputs = inputs,
    version = as.character(version), params = params, enabled = enabled, cache_dir = cache_dir,
    depends = depends, group = group, description = description, content = content, skip = skip, estimate = estimate,
    status_file = status_file, strict_inputs = strict_inputs, small_collections = small_collections)
  invisible(id)
}

#' Remove a registered collection product
#' @param id character
#' @return logical, TRUE if it was registered
#' @export
collection_product_unregister <- function(id) {
  had <- !is.null(collection_products_env$registry[[id]])
  collection_products_env$registry[[id]] <- NULL
  invisible(had)
}

#' List registered collection products
#' @param group character or NULL (all groups)
#' @return data.table(id, version, group, depends, cache_dir, description)
#' @export
collection_products <- function(group = NULL) {
  reg <- collection_products_env$registry
  if (!is.null(group)) reg <- reg[vapply(reg, function(p) p$group %in% group, logical(1))]
  data.table::data.table(id = names(reg), version = vapply(reg, `[[`, "", "version"),
    group = vapply(reg, `[[`, "", "group"),
    depends = vapply(reg, function(p) paste(p$depends, collapse = ","), ""),
    cache_dir = vapply(reg, function(p) if (is.null(p$cache_dir)) NA_character_ else p$cache_dir, ""),
    description = vapply(reg, `[[`, "", "description"))
}

#' Context of one collection for the product builders
#'
#' @param collection collection experiment name (\code{all_samples-<Organism>}), an ORFik experiment,
#'   or NULL when \code{dir}, \code{runs} and \code{study} are given (synthetic collections in tests)
#' @param dir collection result folder (default \code{resFolder(df)})
#' @param runs,study character, Run ids in collection order and their study folder names
#' @param organism character, scientific name
#' @param qc_file per-sample QC table (\code{metadata_done_samples_extended_qc.csv}) or NULL
#' @param reference_dir folder of the organism annotation (default the folder of the txdb)
#' @param exp_dir ORFik experiment folder (other collections are found there)
#' @param out_dir root for relative product outputs and caches (default \code{dir}); set it to stage
#'   or test products of a real collection without writing into the collection directory
#' @return list with name, df (or NULL), dir, out_dir, runs, study, organism, libtype, qc_file,
#'   reference_dir, exp_dir
#' @export
collection_product_context <- function(collection = NULL, dir = NULL, runs = NULL, study = NULL,
                                       organism = NULL, qc_file = NULL, reference_dir = NULL,
                                       exp_dir = ORFik::config()["exp"], out_dir = NULL) {
  df <- NULL
  name <- NULL
  libtype <- NA_character_
  if (!is.null(collection)) {
    df <- if (is.character(collection)) ORFik::read.experiment(collection, validate = FALSE,
                                                               output.env = new.env()) else collection
    name <- ORFik::name(df)
    if (is.null(dir)) dir <- ORFik::resFolder(df)
    if (is.null(runs)) runs <- as.character(ORFik::runIDs(df))
    if (is.null(study)) study <- basename(dirname(ORFik::libFolder(df, mode = "all", unique_mappers = FALSE)))
    if (is.null(organism)) organism <- ORFik::organism(df)
    if (is.null(reference_dir)) reference_dir <- dirname(df@txdb)
    libtype <- paste(unique(df$libtype), collapse = ",")
  }
  stopifnot(!is.null(dir), !is.null(runs), length(study) == length(runs), !anyDuplicated(runs))
  if (is.null(name)) name <- basename(dir)
  dir <- normalizePath(dir, mustWork = FALSE)
  list(name = name, df = df, dir = dir, out_dir = if (is.null(out_dir)) dir else normalizePath(out_dir, mustWork = FALSE),
       runs = as.character(runs),
       study = as.character(study), organism = organism, libtype = libtype, qc_file = qc_file,
       reference_dir = reference_dir, exp_dir = unname(exp_dir))
}

# Absolute path of a product file: relative paths are relative to the output root (the collection
# directory unless ctx$out_dir is set).
collection_product_path <- function(ctx, path) {
  path <- path.expand(path)
  abs <- grepl("^/", path)
  path[!abs] <- file.path(if (is.null(ctx$out_dir)) ctx$dir else ctx$out_dir, path[!abs])
  path
}

# Size + mtime signature of input files (missing: NA); directories are listed recursively.
collection_product_input_sig <- function(paths) {
  paths <- sort(unique(path.expand(as.character(paths))))
  if (!length(paths)) return(data.table::data.table(path = character(), size = numeric(), mtime = numeric()))
  isdir <- dir.exists(paths)
  if (any(isdir)) paths <- sort(unique(c(paths[!isdir],
                                         unlist(lapply(paths[isdir], list.files, recursive = TRUE, full.names = TRUE)))))
  info <- file.info(paths, extra_cols = FALSE)
  data.table::data.table(path = paths, size = as.numeric(info$size), mtime = round(as.numeric(info$mtime), 3))
}

# Signatures compared column by column (data.table attributes do not survive saveRDS identically)
collection_product_same_sig <- function(a, b) {
  identical(a$path, b$path) && identical(a$size, b$size) && identical(a$mtime, b$mtime)
}

collection_product_manifest_path <- function(outputs, id) {
  file.path(dirname(outputs[[1L]]), paste0(".", id, ".manifest.rds"))
}

# Signature of one product for one collection: everything that decides staleness. `content` holds the
# fingerprint specs without digests (digests are computed only to build or when a file changed).
collection_product_signature <- function(p, ctx) {
  content <- if (is.null(p$content)) list() else p$content(ctx)
  content <- lapply(content[!vapply(content, function(e) is.null(e$path) || is.na(e$path), logical(1))], function(e)
    collection_product_content_spec(e$path, e$key_col, e$keys, e$cols))
  list(id = p$id, version = p$version, params = p$params(ctx), runs_digest = digest::digest(ctx$runs),
       inputs = collection_product_input_sig(p$inputs(ctx)), content = content)
}

#' Content fingerprint spec (see collection_product_register(content =))
#' @noRd
collection_product_content_spec <- function(path, key_col, keys, cols) {
  keys <- sort(unique(as.character(keys)))
  list(path = path.expand(as.character(path)), key_col = key_col, cols = sort(unique(c(key_col, as.character(cols)))),
       keys = keys, keys_digest = digest::digest(keys, algo = "xxhash64"))
}

#' Fingerprint of the rows key_col \%in\% keys over cols of a table (csv/tsv via fread, or fst)
#'
#' Columns are read as character, missing columns left out, columns sorted, rows sorted, NA written
#' as "\\001NA", xxhash64. Identical to RiboCrypt's rc_product_content_digest().
#' @param path,key_col,keys,cols see collection_product_register(content =)
#' @return character(1); NA when the file is missing
#' @export
collection_product_content_digest <- function(path, key_col, keys, cols) {
  path <- path.expand(path)
  if (!file.exists(path)) return(NA_character_)
  cols <- sort(unique(c(key_col, cols)))
  if (grepl("\\.fst$", path)) {
    tab <- fst::read_fst(path, columns = intersect(cols, fst::metadata_fst(path)$columnNames), as.data.table = TRUE)
    for (j in names(tab)) data.table::set(tab, j = j, value = as.character(tab[[j]]))
  } else {
    sel <- intersect(cols, names(data.table::fread(path, nrows = 0L, showProgress = FALSE)))
    tab <- if (length(sel)) data.table::fread(path, select = sel, colClasses = "character", showProgress = FALSE) else
      data.table::data.table()
  }
  if (!key_col %in% names(tab)) return("no key column")
  use <- intersect(cols, names(tab))
  x <- tab[tab[[key_col]] %in% as.character(keys), use, with = FALSE]
  data.table::setorderv(x, use, na.last = TRUE)
  digest::digest(list(use, lapply(x, function(v) { v[is.na(v)] <- "\001NA"; v })), algo = "xxhash64")
}

# Content specs with their current digests
collection_product_content_record <- function(content) {
  lapply(content, function(e) { e$digest <- collection_product_content_digest(e$path, e$key_col, e$keys, e$cols); e })
}

# Inputs (indices into sig$inputs) whose size/mtime changed but whose recorded fingerprints still match
collection_product_content_same <- function(old, sig, changed) {
  if (!length(old$content) || !length(changed)) return(rep(FALSE, length(changed)))
  key <- function(e) paste(path.expand(e$path), e$key_col, paste(e$cols, collapse = ","), e$keys_digest)
  vapply(changed, function(i) {
    path <- sig$inputs$path[i]
    if (is.na(sig$inputs$size[i])) return(FALSE)
    olds <- old$content[vapply(old$content, function(e) identical(path.expand(e$path), path), logical(1))]
    news <- sig$content[vapply(sig$content, function(e) identical(path.expand(e$path), path), logical(1))]
    # same selection (rows, columns) as at the build, and every digest unchanged
    if (!length(olds) || !setequal(vapply(olds, key, ""), vapply(news, key, ""))) return(FALSE)
    all(vapply(olds, function(e) identical(collection_product_content_digest(path, e$key_col, e$keys, e$cols), e$digest), logical(1)))
  }, logical(1))
}

# Why a product is stale ("" when fresh)
collection_product_stale_reason <- function(old, sig, outputs) {
  if (!all(file.exists(outputs))) return("output missing")
  if (is.null(old)) return("no manifest")
  if (!identical(old$version, sig$version)) return(paste0("version ", old$version, " -> ", sig$version))
  if (!identical(old$params, sig$params)) return("parameters changed")
  if (!identical(old$runs_digest, sig$runs_digest)) return("libraries changed")
  a <- old$inputs; b <- sig$inputs
  if (!identical(a$path, b$path)) {
    added <- setdiff(b$path, a$path); removed <- setdiff(a$path, b$path)
    return(sprintf("input set changed (+%d, -%d)", length(added), length(removed)))
  }
  changed <- which(!(mapply(identical, a$size, b$size) & mapply(identical, a$mtime, b$mtime)))
  if (length(changed)) {
    same <- collection_product_content_same(old, sig, changed)
    if (all(same)) return(structure("", restamp = TRUE))
    changed <- changed[!same]
    return(sprintf("%d input(s) changed, e.g. %s", length(changed), basename(b$path[changed[1]])))
  }
  ""
}

# Status file of a product (status_file =): why there is no (new) output. key: signature digest of a skip found by the
# builder, so the same inputs are not tried again. A built product has no status file.
collection_product_write_status <- function(path, id, status, reason, key = "") {
  old <- collection_product_read_status(path)
  if (identical(c(old$status, old$reason, old$key), c(status, reason, key))) return(invisible(FALSE))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp-", Sys.getpid())
  jsonlite::write_json(list(product = id, status = status, reason = reason, key = key,
                            date_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")), tmp, auto_unbox = TRUE, pretty = TRUE)
  collection_product_publish(tmp, path)
}

collection_product_read_status <- function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  tryCatch(jsonlite::read_json(path), error = function(e) NULL)
}

collection_product_signature_key <- function(sig) {
  digest::digest(list(sig$version, sig$params, sig$runs_digest, lapply(sig$inputs, unclass)), algo = "xxhash64")
}

# Move a finished temporary file or directory over the output.
collection_product_publish <- function(tmp, final) {
  if (!file.exists(tmp)) stop("Builder did not write ", final)
  if (dir.exists(tmp)) {
    old <- NULL
    if (dir.exists(final)) {
      old <- paste0(final, ".old-", Sys.getpid())
      if (!file.rename(final, old)) stop("Cannot move old output aside: ", final)
    }
    if (!file.rename(tmp, final)) {
      if (!is.null(old)) file.rename(old, final)
      stop("Cannot publish ", final)
    }
    if (!is.null(old)) unlink(old, recursive = TRUE)
  } else if (!file.rename(tmp, final)) stop("Cannot publish ", final)
  invisible(final)
}

# Registered products in dependency order (stable within the registry order).
collection_products_ordered <- function(ids) {
  reg <- collection_products_env$registry
  out <- character()
  visit <- function(id, path = character()) {
    if (id %in% out) return()
    if (id %in% path) stop("Cyclic product dependencies: ", paste(c(path, id), collapse = " -> "))
    p <- reg[[id]]
    for (d in intersect(p$depends, names(reg))) visit(d, c(path, id))
    out <<- c(out, id)
  }
  for (id in ids) visit(id)
  out[out %in% ids | out %in% unlist(lapply(reg[ids], `[[`, "depends"))]
}

#' Build or update the registered products of one collection
#'
#' For every selected, enabled product: compare version, parameters, library set and input file
#' signatures (size, modification time) with the manifest next to the first output; rebuild when
#' anything differs or an output is missing. Builders write temporary paths that are renamed over the
#' outputs (atomic per file); the manifest is written last. One file lock per product (a product locked
#' by another process is reported as \code{"locked"} and skipped). A failing builder is reported and
#' does not stop the other products.
#' @param collection collection name, ORFik experiment, or a context from
#'   \code{\link{collection_product_context}}
#' @param products character, product ids (default all registered products of \code{group})
#' @param group character, product group(s) when \code{products} is NULL
#' @param force logical, rebuild even when fresh
#' @param dry_run logical, only report the status (nothing is written)
#' @param adopt logical, for products whose outputs exist but have no manifest yet (built before the
#'   registry), write the manifest from the current inputs instead of rebuilding (status "adopted")
#' @param restamp logical, when inputs were rewritten with unchanged content fingerprints, write their
#'   new size/mtime into the manifest (status "fresh", reason "restamped")
#' @param ... passed to \code{collection_product_context()} when \code{collection} is not a context
#' @return data.table(id, status, reason, seconds, outputs), invisibly (seconds: build time, in a dry run the estimate of
#'   products that have one); status is one of
#'   fresh, stale, built, adopted, disabled, skipped, locked, failed, and in a dry run "stale (upstream)" for
#'   products depending on a stale one
#' @export
collection_products_update <- function(collection, products = NULL, group = "app", force = FALSE,
                                       dry_run = FALSE, adopt = FALSE, restamp = TRUE, ...) {
  ctx <- if (is.list(collection) && !is.null(collection$runs) && !is.null(collection$dir)) collection else
    collection_product_context(collection, ...)
  reg <- collection_products_env$registry
  if (is.null(products)) products <- names(reg)[vapply(reg, function(p) p$group %in% group, logical(1))]
  unknown <- setdiff(products, names(reg))
  if (length(unknown)) stop("Unknown collection product(s): ", paste(unknown, collapse = ", "))
  ids <- collection_products_ordered(products)
  ids <- ids[ids %in% products]
  message("- Collection products for ", ctx$name, ": ", length(ids), if (dry_run) " (dry run)")
  stale_ids <- character()
  res <- lapply(ids, function(id) {
    p <- reg[[id]]
    row <- function(status, reason = "", seconds = NA_real_, outputs = character())
      data.table::data.table(id = id, status = status, reason = reason, seconds = seconds,
                             outputs = paste(outputs, collapse = ";"))
    on <- tryCatch(isTRUE(p$enabled(ctx)), error = function(e) FALSE)
    if (!on) return(row("disabled"))
    outputs <- collection_product_path(ctx, p$outputs(ctx))
    status_file <- if (!is.null(p$status_file)) collection_product_path(ctx, p$status_file)
    note <- function(status, reason, key = "") if (!is.null(status_file) && !dry_run)
      try(collection_product_write_status(status_file, id, status, reason, key), silent = TRUE)
    why <- tryCatch(p$skip(ctx), error = function(e) e)
    if (inherits(why, "error")) { note("failed", conditionMessage(why)); return(row("failed", conditionMessage(why))) }
    if (nzchar(why)) { note("skipped", why); return(row("skipped", why, outputs = outputs)) }
    pctx <- ctx
    if (!is.null(p$cache_dir)) pctx$cache_dir <- collection_product_path(ctx, p$cache_dir)
    manifest <- collection_product_manifest_path(outputs, id)
    sig <- tryCatch(collection_product_signature(p, pctx), error = function(e) e)
    if (inherits(sig, "error")) { note("failed", conditionMessage(sig)); return(row("failed", conditionMessage(sig))) }
    earlier <- collection_product_read_status(status_file)
    if (!force && identical(earlier$status, "skipped") && identical(earlier$key, collection_product_signature_key(sig)))
      return(row("skipped", earlier$reason, outputs = outputs))
    old <- if (file.exists(manifest)) tryCatch(readRDS(manifest), error = function(e) NULL)
    reason <- if (force) "forced" else collection_product_stale_reason(old, sig, outputs)
    if (dry_run) {
      upstream <- intersect(p$depends, stale_ids)
      if (!nzchar(reason) && length(upstream)) {
        stale_ids <<- c(stale_ids, id)
        return(row("stale (upstream)", paste("after", paste(upstream, collapse = ",")), outputs = outputs))
      }
      if (nzchar(reason)) stale_ids <<- c(stale_ids, id)
      secs <- if (nzchar(reason) && !is.null(p$estimate)) tryCatch(as.numeric(p$estimate(pctx, old, sig)), error = function(e) NA_real_)
      return(row(if (nzchar(reason)) "stale" else "fresh", reason, if (is.null(secs)) NA_real_ else secs, outputs))
    }
    if (!nzchar(reason) && isTRUE(attr(reason, "restamp")) && restamp) {
      # Inputs rewritten with the same used content: record their new size/mtime (unless they changed again)
      if (collection_product_same_sig(collection_product_input_sig(p$inputs(pctx)), sig$inputs)) {
        new <- old
        new$inputs <- sig$inputs
        new$restamped_at <- format(Sys.time(), tz = "UTC", usetz = TRUE)
        mtmp <- paste0(manifest, ".tmp-", Sys.getpid())
        saveRDS(new, mtmp)
        collection_product_publish(mtmp, manifest)
        return(row("fresh", "restamped (inputs rewritten, used content unchanged)", outputs = outputs))
      }
    }
    if (!nzchar(reason)) return(row("fresh", outputs = outputs))
    if (adopt && identical(reason, "no manifest")) {
      sig$content <- collection_product_content_record(sig$content)
      sig$built_at <- NA_character_
      sig$adopted_at <- format(Sys.time(), tz = "UTC", usetz = TRUE)
      sig$outputs <- outputs
      mtmp <- paste0(manifest, ".tmp-", Sys.getpid())
      saveRDS(sig, mtmp)
      collection_product_publish(mtmp, manifest)
      return(row("adopted", "existing outputs, manifest written", outputs = outputs))
    }
    for (d in unique(dirname(outputs))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    if (!is.null(pctx$cache_dir)) dir.create(pctx$cache_dir, recursive = TRUE, showWarnings = FALSE)
    lock <- filelock::lock(file.path(dirname(outputs[[1L]]), paste0(".", id, ".lock")), timeout = 0)
    if (is.null(lock)) return(row("locked", "another build holds the lock", outputs = outputs))
    on.exit(filelock::unlock(lock), add = TRUE)
    message("-- ", id, ": building (", reason, ")")
    tmp <- stats::setNames(paste0(outputs, ".tmp-", Sys.getpid()), names(outputs))
    t0 <- Sys.time()
    built <- tryCatch({
      # fingerprints before the build; the input check after the build proves they are the used content
      sig$content <- collection_product_content_record(sig$content)
      p$builder(pctx, tmp)
      # Inputs rewritten during the build: publish nothing, the next run rebuilds
      if (p$strict_inputs && !collection_product_same_sig(collection_product_input_sig(p$inputs(pctx)), sig$inputs))
        stop("inputs changed during the build")
      for (k in seq_along(outputs)) collection_product_publish(tmp[[k]], outputs[[k]])
      TRUE
    }, error = function(e) e)
    unlink(tmp[file.exists(tmp)], recursive = TRUE)
    secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2)
    if (inherits(built, "collection_product_skip")) {
      note("skipped", conditionMessage(built), collection_product_signature_key(sig))
      return(row("skipped", conditionMessage(built), secs, outputs))
    }
    if (inherits(built, "error")) {
      note("failed", conditionMessage(built))
      warning("Collection product ", id, " failed for ", ctx$name, ": ", conditionMessage(built), call. = FALSE)
      return(row("failed", conditionMessage(built), secs, outputs))
    }
    sig$built_at <- format(Sys.time(), tz = "UTC", usetz = TRUE)
    sig$seconds <- secs
    sig$outputs <- outputs
    mtmp <- paste0(manifest, ".tmp-", Sys.getpid())
    saveRDS(sig, mtmp)
    collection_product_publish(mtmp, manifest)
    if (!is.null(status_file)) unlink(status_file)
    row("built", reason, secs, outputs)
  })
  res <- data.table::rbindlist(res)
  if (nrow(res)) message(paste0("-- ", res$id, ": ", res$status, ifelse(nzchar(res$reason), paste0(" (", res$reason, ")"), ""),
                                collapse = "\n"))
  invisible(res)
}

#' Build or update the registered products of several organism collections
#'
#' Same calling convention as \code{fst_megaformat_make()} / \code{meta_meta_motif_motif()}; run it
#' after those steps and \code{metadata_qc_table()} (their outputs are inputs of the app products).
#' Without \code{organisms}, the organism collections of at most 10 libraries are visited too, for the products registered
#' with \code{small_collections = TRUE} (e.g. \code{depletion_oligos}).
#' @param all_exp,lib_type,organisms as in \code{fst_megaformat_make()}
#' @param qc_file per-sample QC table, default \code{<project>/metadata_done_samples_extended_qc.csv}
#'   of \code{config} for Ribo-seq (NULL otherwise)
#' @param config pipeline config used for the default \code{qc_file}
#' @param products,group,force,dry_run,adopt see \code{collection_products_update()}
#' @param ... passed to \code{collection_product_context()} (e.g. \code{out_dir})
#' @return data.table of statuses with a collection column, invisibly
#' @export
collection_products_make <- function(all_exp = list.experiments(validate = FALSE, pattern = "all_samples", libtypeExclusive = lib_type),
                                     lib_type = "RFP",
                                     organisms = unique(all_exp[!(organism %in% "all_species")][samples > 10][order(samples, decreasing = TRUE)]$name),
                                     qc_file = NULL, config = NULL, products = NULL, group = "app",
                                     force = FALSE, dry_run = FALSE, adopt = FALSE, ...) {
  if (is.null(qc_file) && identical(lib_type, "RFP") && !is.null(config))
    qc_file <- file.path(config$project, "metadata_done_samples_extended_qc.csv")
  small <- character()
  if (missing(organisms)) small <- all_exp[!(organism %in% "all_species") & samples <= 10 &
                                             name == organism_collection_exp_name(organism)][order(samples, decreasing = TRUE)]$name
  reg <- collection_products_env$registry
  small_ids <- names(reg)[vapply(reg, function(p) isTRUE(p$small_collections) &&
                                   (if (is.null(products)) p$group %in% group else p$id %in% products), logical(1))]
  if (!length(small_ids)) small <- character()
  out <- lapply(c(organisms, small), function(org) {
    res <- tryCatch(collection_products_update(org, products = if (org %in% small) small_ids else products, group = group, force = force,
                                               dry_run = dry_run, adopt = adopt, qc_file = qc_file, ...),
                    error = function(e) {
                      warning("Collection products failed for ", org, ": ", conditionMessage(e), call. = FALSE)
                      data.table::data.table(id = NA_character_, status = "failed", reason = conditionMessage(e),
                                             seconds = NA_real_, outputs = "")
                    })
    res[, collection := org]
  })
  invisible(data.table::rbindlist(out, fill = TRUE))
}

#' Per-study cache for product builders
#'
#' Returns the cached value for one study when \code{key} (any R object, typically input signatures)
#' is unchanged, else computes, stores (atomically) and returns it. Use inside a builder with
#' \code{ctx$cache_dir}.
#' @param cache_dir character, the product's cache directory
#' @param study character, study name (file name stem)
#' @param key any R object identifying the inputs
#' @param compute function() returning the value
#' @return the value
#' @export
collection_product_study_cache <- function(cache_dir, study, key, compute) {
  f <- file.path(cache_dir, paste0(study, ".rds"))
  key <- digest::digest(if (is.data.frame(key)) lapply(key, unclass) else key)
  if (file.exists(f)) {
    old <- tryCatch(readRDS(f), error = function(e) NULL)
    if (identical(old$key, key)) return(old$value)
  }
  value <- compute()
  tmp <- paste0(f, ".tmp-", Sys.getpid())
  saveRDS(list(key = key, value = value), tmp)
  collection_product_publish(tmp, f)
  value
}
