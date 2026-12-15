# Streaming reader for large uncompressed R serialization files (save() or saveRDS(compress = FALSE), XDR format).
# It walks the object tree without building it. Atomic vectors longer than `big` are skipped: only their type, length
# and file offset are logged, so a 55 GB Seurat object can be scanned with little memory and the values read later by
# seeking. Strings are read in full (gene names, barcodes).
# extract_full_counts() uses it to write the full-transcriptome counts of every Avey et al. section to
# work/full/<donor>_<n>.rds (dgCMatrix, genes x spots) without loading ST_all_samples.rds.

RDS_ESIZE <- c("10" = 4, "13" = 4, "14" = 8, "15" = 16, "24" = 1)  # LGL, INT, REAL, CPLX, RAW
RDS_LISTLIKE <- c(2, 3, 5, 6, 17, 240, 239)                          # LIST, CLO, PROM, LANG, DOT, ATTRLANG, ATTRLIST

rds_open <- function(path, big = 10000) {
  con <- file(path, "rb", raw = TRUE)  # raw: a gzipped file is not decompressed (seeking needs the plain file)
  st <- new.env(parent = emptyenv())
  st$con <- con; st$big <- big; st$refs <- list(); st$log <- list(); st$hook <- NULL
  head <- readBin(con, "raw", 5)
  if (identical(head, charToRaw("RDX3\n"))) {
    if (!identical(readBin(con, "raw", 2), charToRaw("X\n"))) stop(path, " is not an XDR save() file")
  } else if (identical(head[1:2], charToRaw("X\n"))) {
    seek(con, 2)
  } else {
    stop(path, " is not an uncompressed XDR file (save(compress = FALSE) or saveRDS(compress = FALSE))")
  }
  st$version <- rds_int(st); rds_int(st); rds_int(st)  # format version, writer and minimal reader versions
  if (st$version == 3) readBin(con, "raw", rds_int(st))  # native encoding
  st
}

rds_int <- function(st, n = 1) {
  v <- readBin(st$con, "integer", n, size = 4, endian = "big")
  if (length(v) < n) stop("unexpected end of file")
  v
}

rds_length <- function(st) {
  n <- rds_int(st)
  if (n == -1) { hl <- rds_int(st, 2); n <- hl[1] * 2^32 + (hl[2] %% 2^32) }
  n
}

rds_bytes <- function(st, n) if (n > 0) readBin(st$con, "raw", n) else raw(0)

rds_string <- function(st) {
  n <- rds_int(st)
  if (n == -1) NA_character_ else rawToChar(rds_bytes(st, n))
}

rds_add_ref <- function(st, o) st$refs[[length(st$refs) + 1L]] <- o

rds_pairlist_attrs <- function(a) {
  out <- list()
  while (is.list(a) && identical(a$typ, 2)) { out[[if (is.null(a$tag)) "" else a$tag]] <- a$value[[1]]; a <- a$value[[2]] }
  out
}

rds_attrs <- function(st, has_attr) if (has_attr) rds_pairlist_attrs(rds_item(st)) else list()

rds_string_vec <- function(st) {  # InStringVec: 0, length, CHARSXP items
  if (rds_int(st) != 0) stop("bad string vector")
  n <- rds_int(st)
  vapply(seq_len(n), function(i) rds_item(st), character(1))
}

rds_item <- function(st, flags = rds_int(st)) {
  o <- rds_item0(st, flags)
  if (!is.null(st$hook)) st$hook(o)
  o
}

rds_item0 <- function(st, flags) {
  typ <- bitwAnd(flags, 255L)
  has_attr <- bitwAnd(flags, 512L) != 0
  has_tag <- bitwAnd(flags, 1024L) != 0
  if (typ == 254) return(NULL)                                       # NILVALUE
  if (typ %in% c(242, 241, 253, 252, 251, 247)) return(list(typ = typ)) # special environments and markers
  if (typ == 255) {                                                  # REFSXP
    i <- bitwShiftR(flags, 8L)
    if (i == 0) i <- rds_int(st)
    return(st$refs[[i]])
  }
  if (typ %in% c(248, 249, 250)) {                                   # PERSIST, NAMESPACE, PACKAGE
    o <- list(typ = typ, value = rds_string_vec(st)); rds_add_ref(st, o); return(o)
  }
  if (typ == 1) {                                                    # SYM
    nm <- rds_item(st); rds_add_ref(st, nm); return(nm)
  }
  if (typ == 4) {                                                    # ENV
    o <- list(typ = 4); rds_add_ref(st, o); rds_int(st)              # locked
    for (k in 1:4) rds_item(st)                                      # enclos, frame, hashtab, attributes
    return(o)
  }
  if (typ %in% RDS_LISTLIKE) {                                       # pairlists, read without recursing on the cdr
    nodes <- list()
    repeat {
      attr <- if (has_attr) rds_pairlist_attrs(rds_item(st)) else list()
      tag <- if (has_tag) rds_item(st) else NULL
      car <- rds_item(st)
      nodes[[length(nodes) + 1L]] <- list(typ = if (typ %in% c(2, 239)) 2 else typ, attr = attr, tag = tag, car = car)
      flags <- rds_int(st)
      typ <- bitwAnd(flags, 255L)
      if (!(typ %in% RDS_LISTLIKE)) break
      has_attr <- bitwAnd(flags, 512L) != 0; has_tag <- bitwAnd(flags, 1024L) != 0
    }
    out <- rds_item(st, flags)
    for (k in rev(seq_along(nodes))) {
      nd <- nodes[[k]]
      out <- list(typ = nd$typ, value = list(nd$car, out), attr = nd$attr, tag = nd$tag)
    }
    return(out)
  }
  if (typ %in% c(22, 23)) {                                          # EXTPTR, WEAKREF
    o <- list(typ = typ); rds_add_ref(st, o)
    if (typ == 22) { rds_item(st); rds_item(st) }
    o$attr <- rds_attrs(st, has_attr); return(o)
  }
  if (typ %in% c(7, 8)) return(list(typ = typ, value = rawToChar(rds_bytes(st, rds_int(st)))))  # SPECIAL, BUILTIN
  if (typ == 9) return(rds_string(st))                               # CHARSXP
  if (as.character(typ) %in% names(RDS_ESIZE)) {                     # atomic vectors
    es <- RDS_ESIZE[[as.character(typ)]]
    n <- rds_length(st); off <- seek(st$con)
    if (n > st$big) {
      seek(st$con, off + n * es)
      v <- list(typ = typ, n = n, off = off, vecref = TRUE)
      st$log[[length(st$log) + 1L]] <- v
    } else {
      v <- rds_read_vec(st, typ, n)
    }
    attr <- rds_attrs(st, has_attr)
    return(if (length(attr)) list(typ = typ, value = v, attr = attr) else v)
  }
  if (typ == 16) {                                                   # STRSXP
    n <- rds_length(st)
    v <- vapply(seq_len(n), function(i) { s <- rds_item(st); if (is.character(s)) s else NA_character_ }, character(1))
    attr <- rds_attrs(st, has_attr)
    return(if (length(attr)) list(typ = 16, value = v, attr = attr) else v)
  }
  if (typ %in% c(19, 20)) {                                          # VECSXP, EXPRSXP
    n <- rds_length(st)
    v <- lapply(seq_len(n), function(i) rds_item(st))
    return(list(typ = typ, value = v, attr = rds_attrs(st, has_attr)))
  }
  if (typ == 25) return(list(typ = 25, attr = rds_attrs(st, has_attr)))  # S4: slots are attributes
  if (typ == 238) {                                                  # ALTREP: class info, state, attributes
    info <- rds_item(st); state <- rds_item(st); attr <- rds_item(st)
    return(list(typ = 238, value = list(info = info, state = state), attr = rds_pairlist_attrs(attr)))
  }
  stop("unsupported SEXP type ", typ, " at byte ", seek(st$con))
}

rds_read_vec <- function(st, typ, n, start = 0) {  # n values of a vector of type typ, from the current position + start
  if (n == 0) return(vector(c("10" = "logical", "13" = "integer", "14" = "double", "15" = "complex", "24" = "raw")[[as.character(typ)]], 0))
  if (start > 0) seek(st$con, seek(st$con) + start * RDS_ESIZE[[as.character(typ)]])
  switch(as.character(typ),
         "10" = readBin(st$con, "integer", n, size = 4, endian = "big"),
         "13" = readBin(st$con, "integer", n, size = 4, endian = "big"),
         "14" = readBin(st$con, "double", n, size = 8, endian = "big"),
         "15" = readBin(st$con, "complex", n, size = 16, endian = "big"),
         "24" = readBin(st$con, "raw", n))
}

rds_vecref_read <- function(st, v, start = 0, stop = v$n) {  # values [start, stop) of a logged vector (0-based)
  seek(st$con, v$off + start * RDS_ESIZE[[as.character(v$typ)]])
  rds_read_vec(st, v$typ, stop - start)
}

# Writes work/full/<donor>_<n>.rds for every section of the counts matrix (the first dgCMatrix of the file).
# Each section's spots are a contiguous block of columns (metadata order), named like work/sub/ (slide A1-D1 -> 1-4).
extract_full_counts <- function(rds_file, meta_file, work_dir = "work", min_genes = 30000, min_spots = 200000, big = 5000) {
  st <- rds_open(rds_file, big = big)
  on.exit(close(st$con))
  got <- new.env()
  st$hook <- function(o) {
    if (is.character(o) && length(o) > min_genes && !is.na(o[1]) && is.null(got$genes)) got$genes <- o
    else if (is.character(o) && length(o) > min_spots && !is.na(o[1]) && is.null(got$bcs)) got$bcs <- o
    if (!is.null(got$bcs) && length(st$log) >= 3) stop(structure(class = c("rds_stop", "condition"), list(message = "", call = NULL)))
  }
  done <- tryCatch({ rds_item(st); FALSE }, rds_stop = function(e) TRUE)
  if (!done) stop("no counts matrix with gene and barcode names found in ", rds_file)
  st$hook <- NULL
  vi <- st$log[[1]]; vp <- st$log[[2]]; vx <- st$log[[3]]  # dgCMatrix slots i, p, x
  genes <- got$genes; bcs <- got$bcs
  if (vp$n != length(bcs) + 1 || vi$n != vx$n) stop("unexpected dgCMatrix layout in ", rds_file)
  p <- rds_vecref_read(st, vp)

  m <- data.table::fread(meta_file, select = c("barcode", "section"))
  smap <- data.table::fread(file.path(work_dir, "full_section_map.csv"))
  pos <- c(A1 = "1", B1 = "2", C1 = "3", D1 = "4")
  out_dir <- file.path(work_dir, "full")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  for (sec in unique(m$section)) {
    idx <- which(m$section == sec) - 1  # 0-based columns
    a <- min(idx); b <- max(idx) + 1
    if (b - a != length(idx)) stop("spots of section ", sec, " are not contiguous in ", meta_file)
    ds <- strsplit(smap$sec[match(sec, smap$section)], "_")[[1]]
    if (length(ds) != 2 || !ds[2] %in% names(pos)) stop("section ", sec, " missing from full_section_map.csv")
    s <- p[a + 1]; e <- p[b + 1]
    M <- new("dgCMatrix", i = as.integer(rds_vecref_read(st, vi, s, e)), p = as.integer(p[(a + 1):(b + 1)] - s),
             x = as.numeric(as.integer(rds_vecref_read(st, vx, s, e))), Dim = c(length(genes), as.integer(b - a)),
             Dimnames = list(genes, bcs[(a + 1):b]))
    saveRDS(M, file.path(out_dir, paste0(ds[1], "_", pos[[ds[2]]], ".rds")))
  }
  invisible(TRUE)
}
