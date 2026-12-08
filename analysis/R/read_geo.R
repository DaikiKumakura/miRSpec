# Read a GEO Series Matrix (one platform) into expression + sample annotation.
read_series_matrix <- function(path) {
    lines <- readLines(gzfile(path), warn = FALSE)
    begin <- grep("^!series_matrix_table_begin", lines)
    end <- grep("^!series_matrix_table_end", lines)
    stopifnot(length(begin) == 1L, length(end) == 1L)
    meta <- lines[seq_len(begin - 1L)]
    field <- function(key) {
        rows <- meta[startsWith(meta, paste0(key, "\t"))]
        lapply(strsplit(rows, "\t", fixed = TRUE),
               function(v) gsub('^"|"$', "", v[-1L]))
    }
    ids <- field("!Sample_geo_accession")[[1L]]
    table <- utils::read.delim(text = lines[(begin + 1L):(end - 1L)], check.names = FALSE,
                               quote = "\"")
    stopifnot(identical(colnames(table)[-1L], ids), !anyDuplicated(table[[1L]]))
    x <- t(as.matrix(table[, -1L]))
    colnames(x) <- table[[1L]]
    list(expression = x, ids = ids, field = field)
}
