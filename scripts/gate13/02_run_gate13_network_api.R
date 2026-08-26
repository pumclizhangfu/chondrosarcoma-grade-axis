#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1, timeout = 180)
suppressPackageStartupMessages({
  library(httr)
  library(jsonlite)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(igraph)
  library(ggplot2)
})

set.seed(20260820)
root <- normalizePath(getwd())
stopifnot(basename(root) == "chondrosarcoma_grade_ecosystem_project")
res_dir <- file.path(root, "results/gate13")
fig_dir <- file.path(root, "figures/gate13")
ext_dirs <- file.path(root, c("data/external/gate13_chembl", "data/external/gate13_string", "data/external/gate13_gprofiler"))
invisible(lapply(ext_dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

write_tsv <- function(x, path) {
  con <- if (endsWith(path, ".gz")) gzfile(path, open = "wt") else file(path, open = "wt")
  on.exit(close(con), add = TRUE)
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

api_get_json <- function(url, query = list()) {
  r <- RETRY("GET", url, query = query, times = 4, pause_base = 1, pause_cap = 8,
             user_agent("chondrosarcoma-gate13-public-research/1.0"), terminate_on = c(400, 401, 403, 404))
  stop_for_status(r)
  fromJSON(httr::content(r, as = "text", encoding = "UTF-8"), simplifyVector = TRUE)
}

pal0 <- read.delim(file.path(root, "config/gate8_published_palette.tsv"), check.names = FALSE)
pal1 <- read.delim(file.path(root, "config/gate13_published_network_palette.tsv"), check.names = FALSE)
pcol <- setNames(c(pal0$hex, pal1$hex), c(pal0$palette_id, pal1$palette_id))

# -----------------------------------------------------------------------------
# Exact ChEMBL identities, mechanisms, and prespecified stringent bioactivities
# -----------------------------------------------------------------------------
candidates <- read.delim(file.path(root, "config/gate13_candidate_synonym_lock.tsv"), check.names = FALSE)
chembl_identity <- list()
mechanism_rows <- list()
activity_rows <- list()
target_cache <- new.env(parent = emptyenv())
chembl_cache_paths <- file.path(res_dir, c("gate13_chembl_exact_identity.tsv", "gate13_chembl_mechanisms.tsv", "gate13_chembl_stringent_bioactivities.tsv"))
use_chembl_cache <- all(file.exists(chembl_cache_paths)) && all(file.info(chembl_cache_paths)$size > 20L)

fetch_target <- function(target_id) {
  if (exists(target_id, envir = target_cache, inherits = FALSE)) return(get(target_id, envir = target_cache))
  x <- tryCatch(api_get_json(paste0("https://www.ebi.ac.uk/chembl/api/data/target/", target_id, ".json")),
                error = function(e) NULL)
  assign(target_id, x, envir = target_cache)
  x
}

target_symbols <- function(target_obj) {
  if (is.null(target_obj) || is.null(target_obj$target_components) || !length(target_obj$target_components)) return(character())
  tc <- target_obj$target_components
  if (is.data.frame(tc) && "accession" %in% colnames(tc)) acc <- tc$accession else if (is.list(tc)) acc <- vapply(tc, function(z) z$accession %||% NA_character_, character(1)) else acc <- character()
  acc <- unique(acc[!is.na(acc) & nzchar(acc)])
  if (!length(acc)) return(character())
  sy <- tryCatch(suppressMessages(mapIds(org.Hs.eg.db, keys = acc, column = "SYMBOL", keytype = "UNIPROT", multiVals = "first")),
                 error = function(e) setNames(rep(NA_character_, length(acc)), acc))
  unique(unname(sy[!is.na(sy) & nzchar(sy)]))
}

`%||%` <- function(x, y) if (is.null(x) || !length(x) || is.na(x[1])) y else x

for (i in if (use_chembl_cache) integer() else seq_len(nrow(candidates))) {
  drug <- candidates$display_name[i]
  key <- candidates$inchi_key[i]
  mol <- tryCatch(api_get_json(paste0("https://www.ebi.ac.uk/chembl/api/data/molecule/", key, ".json")), error = function(e) NULL)
  returned_key <- if (!is.null(mol)) mol$molecule_structures$standard_inchi_key %||% NA_character_ else NA_character_
  if (is.na(returned_key) || !identical(as.character(returned_key), as.character(key))) {
    mol <- tryCatch(api_get_json(paste0("https://www.ebi.ac.uk/chembl/api/data/molecule/", candidates$known_chembl_id[i], ".json")), error = function(e) NULL)
    returned_key <- if (!is.null(mol)) mol$molecule_structures$standard_inchi_key %||% NA_character_ else NA_character_
  }
  exact <- !is.null(mol) && identical(as.character(returned_key), as.character(key))
  cid <- if (!is.null(mol)) mol$molecule_chembl_id %||% NA_character_ else NA_character_
  chembl_identity[[i]] <- data.frame(candidate = drug, submitted_inchi_key = key,
                                     returned_inchi_key = returned_key,
                                     molecule_chembl_id = cid, pref_name = if (!is.null(mol)) mol$pref_name %||% NA_character_ else NA_character_,
                                     max_phase = if (!is.null(mol)) mol$max_phase %||% NA else NA,
                                     exact_identity = exact, identity_status = if (exact) "EXACT_INCHIKEY_MATCH" else "NOT_EVALUABLE_NO_EXACT_MATCH")
  if (!exact) next

  mech <- api_get_json("https://www.ebi.ac.uk/chembl/api/data/mechanism.json",
                       query = list(molecule_chembl_id = cid, limit = 1000))
  mm <- mech$mechanisms
  if (is.data.frame(mm) && nrow(mm)) {
    for (j in seq_len(nrow(mm))) {
      tid <- mm$target_chembl_id[j]
      to <- fetch_target(tid)
      sy <- target_symbols(to)
      if (!length(sy)) sy <- NA_character_
      mechanism_rows[[length(mechanism_rows) + 1L]] <- data.frame(
        candidate = drug, molecule_chembl_id = cid, target_chembl_id = tid,
        target_pref_name = if (!is.null(to)) to$pref_name else NA_character_,
        target_type = if (!is.null(to)) to$target_type else NA_character_, gene_symbol = sy,
        mechanism_of_action = mm$mechanism_of_action[j], action_type = mm$action_type[j],
        direct_interaction = mm$direct_interaction[j], source = "ChEMBL_mechanism")
    }
  }

  act <- api_get_json("https://www.ebi.ac.uk/chembl/api/data/activity.json",
                      query = list(molecule_chembl_id = cid, assay_type__exact = "B",
                                   target_organism__exact = "Homo sapiens", standard_relation__exact = "=",
                                   pchembl_value__gte = 6, limit = 1000))
  aa <- act$activities
  if (is.data.frame(aa) && nrow(aa)) {
    assay_ids <- unique(aa$assay_chembl_id)
    assays <- list()
    assay_chunks <- split(assay_ids, ceiling(seq_along(assay_ids) / 100))
    for (ach in assay_chunks) {
      bulk <- tryCatch(api_get_json("https://www.ebi.ac.uk/chembl/api/data/assay.json",
                                    query = list(assay_chembl_id__in = paste(ach, collapse = ","), limit = 1000)),
                       error = function(e) NULL)
      if (!is.null(bulk) && is.data.frame(bulk$assays) && nrow(bulk$assays)) {
        for (kk in seq_len(nrow(bulk$assays))) assays[[bulk$assays$assay_chembl_id[kk]]] <- as.list(bulk$assays[kk, , drop = FALSE])
      }
    }
    for (j in seq_len(nrow(aa))) {
      ao <- assays[[aa$assay_chembl_id[j]]]
      conf <- if (!is.null(ao)) suppressWarnings(as.numeric(ao$confidence_score)) else NA_real_
      tid <- aa$target_chembl_id[j]
      to <- fetch_target(tid)
      ttype <- if (!is.null(to)) to$target_type else NA_character_
      if (is.na(conf) || conf < 8 || !identical(ttype, "SINGLE PROTEIN")) next
      sy <- target_symbols(to)
      if (!length(sy)) next
      activity_rows[[length(activity_rows) + 1L]] <- data.frame(
        candidate = drug, molecule_chembl_id = cid, activity_id = aa$activity_id[j], assay_chembl_id = aa$assay_chembl_id[j],
        assay_confidence_score = conf, target_chembl_id = tid, target_pref_name = to$pref_name,
        target_type = ttype, gene_symbol = sy, standard_type = aa$standard_type[j],
        standard_relation = aa$standard_relation[j], standard_value = aa$standard_value[j],
        standard_units = aa$standard_units[j], pchembl_value = aa$pchembl_value[j],
        source = "ChEMBL_stringent_bioactivity")
    }
  }
}

if (use_chembl_cache) {
  identity_df <- read.delim(chembl_cache_paths[1], check.names = FALSE)
  mechanism_df <- read.delim(chembl_cache_paths[2], check.names = FALSE)
  activity_df <- read.delim(chembl_cache_paths[3], check.names = FALSE)
} else {
  identity_df <- do.call(rbind, chembl_identity)
  mechanism_df <- if (length(mechanism_rows)) unique(do.call(rbind, mechanism_rows)) else data.frame()
  activity_df <- if (length(activity_rows)) unique(do.call(rbind, activity_rows)) else data.frame()
  write_tsv(identity_df, chembl_cache_paths[1])
  write_tsv(mechanism_df, chembl_cache_paths[2])
  write_tsv(activity_df, chembl_cache_paths[3])
}

# Rebuild gene-level target evidence without conflating evidence types.
base_targets <- read.delim(file.path(res_dir, "gate13_frozen_target_evidence.tsv"), check.names = FALSE)
extra_targets <- list()
if (nrow(mechanism_df)) extra_targets[[length(extra_targets) + 1L]] <- unique(data.frame(candidate = mechanism_df$candidate, source = "CHEMBL_MECHANISM", evidence_type = "curated_mechanism", token = mechanism_df$target_chembl_id, gene_symbol = mechanism_df$gene_symbol))
if (nrow(activity_df)) extra_targets[[length(extra_targets) + 1L]] <- unique(data.frame(candidate = activity_df$candidate, source = "CHEMBL_ACTIVITY", evidence_type = "stringent_bioactivity", token = activity_df$target_chembl_id, gene_symbol = activity_df$gene_symbol))
all_targets <- unique(do.call(rbind, c(list(base_targets), extra_targets)))
all_targets <- all_targets[!is.na(all_targets$gene_symbol) & nzchar(all_targets$gene_symbol), ]
write_tsv(all_targets, file.path(res_dir, "gate13_all_target_evidence.tsv"))

ctd_path <- file.path(res_dir, "gate13_ctd_exact_human_interactions.tsv")
ctd <- if (file.info(ctd_path)$size > 1L) read.delim(ctd_path, check.names = FALSE) else data.frame()
target_source_summary <- do.call(rbind, lapply(candidates$display_name, function(drug) {
  srcs <- c("GDSC_GATE12", "CTD_DIRECT", "CHEMBL_MECHANISM", "CHEMBL_ACTIVITY")
  sets <- list(
    GDSC_GATE12 = unique(all_targets$gene_symbol[all_targets$candidate == drug & all_targets$source == "GDSC_GATE12"]),
    CTD_DIRECT = if (nrow(ctd)) unique(ctd$GeneSymbol[ctd$candidate == drug]) else character(),
    CHEMBL_MECHANISM = unique(all_targets$gene_symbol[all_targets$candidate == drug & all_targets$source == "CHEMBL_MECHANISM"]),
    CHEMBL_ACTIVITY = unique(all_targets$gene_symbol[all_targets$candidate == drug & all_targets$source == "CHEMBL_ACTIVITY"])
  )
  data.frame(candidate = drug, source = srcs, n_genes = vapply(sets, length, integer(1)), genes = vapply(sets, function(x) paste(sort(x), collapse = ";"), character(1)))
}))
write_tsv(target_source_summary, file.path(res_dir, "gate13_target_source_summary.tsv"))

# -----------------------------------------------------------------------------
# Eligible network genes, STRING stable-version network, no first-shell expansion
# -----------------------------------------------------------------------------
eligible0 <- read.delim(file.path(res_dir, "gate13_network_eligible_genes.tsv"), check.names = FALSE)
eligible_genes <- sort(unique(c(eligible0$gene_symbol, all_targets$gene_symbol)))
write_tsv(data.frame(gene_symbol = eligible_genes), file.path(res_dir, "gate13_network_query_genes.tsv"))

ver_resp <- RETRY("GET", "https://string-db.org/api/json/version", times = 4,
                  user_agent("chondrosarcoma-gate13-public-research/1.0"))
stop_for_status(ver_resp)
string_ver <- fromJSON(httr::content(ver_resp, as = "text", encoding = "UTF-8"))
stable_address <- as.character(string_ver$stable_address[1])
if (!startsWith(stable_address, "https://")) stable_address <- sub("^http://", "https://", stable_address)
write_tsv(as.data.frame(string_ver), file.path(res_dir, "gate13_string_version.tsv"))

net_resp <- RETRY("POST", paste0(sub("/$", "", stable_address), "/api/tsv/network"),
                  body = list(identifiers = paste(eligible_genes, collapse = "\r"), species = "9606",
                              required_score = "700", add_nodes = "0",
                              caller_identity = "chondrosarcoma_gate13_public_research"), encode = "form",
                  times = 4, pause_base = 1, user_agent("chondrosarcoma-gate13-public-research/1.0"))
stop_for_status(net_resp)
net_txt <- httr::content(net_resp, as = "text", encoding = "UTF-8")
string_edges <- if (nzchar(trimws(net_txt))) read.delim(text = net_txt, check.names = FALSE) else data.frame()
if (nrow(string_edges)) {
  string_edges <- string_edges[string_edges$score >= 0.700 & string_edges$preferredName_A %in% eligible_genes & string_edges$preferredName_B %in% eligible_genes, ]
  string_edges <- string_edges[order(-string_edges$score, string_edges$preferredName_A, string_edges$preferredName_B), ]
}
write_tsv(string_edges, file.path(res_dir, "gate13_string_high_confidence_edges.tsv"))

# -----------------------------------------------------------------------------
# g:Profiler g:SCS enrichment for the frozen eligible network gene set
# -----------------------------------------------------------------------------
gp_resp <- RETRY("POST", "https://biit.cs.ut.ee/gprofiler/api/gost/profile/",
                 body = list(organism = "hsapiens", query = eligible_genes,
                             sources = c("GO:BP", "REAC", "KEGG"), user_threshold = 0.05,
                             significance_threshold_method = "g_SCS", no_evidences = FALSE),
                 encode = "json", times = 4, pause_base = 1,
                 user_agent("chondrosarcoma-gate13-public-research/1.0"))
stop_for_status(gp_resp)
gp_json <- fromJSON(httr::content(gp_resp, as = "text", encoding = "UTF-8"), simplifyVector = FALSE)
gp_result <- gp_json$result
gp_query_order <- vapply(gp_json$meta$query_metadata$queries$query_1, function(z) as.character(z[[1]]), character(1))
if (length(gp_result)) {
  enrich <- do.call(rbind, lapply(gp_result, function(z) {
    ints <- z$intersections %||% list()
    hit <- which(vapply(ints, length, integer(1)) > 0L)
    genes <- gp_query_order[hit]
    data.frame(source = z$source, term_id = z$native, term_name = z$name,
               p_value = as.numeric(z$p_value), significant = isTRUE(z$significant),
               term_size = as.integer(z$term_size), query_size = as.integer(z$query_size),
               intersection_size = as.integer(z$intersection_size), precision = as.numeric(z$precision),
               recall = as.numeric(z$recall), intersection_genes = paste(genes, collapse = ";"))
  }))
  enrich <- enrich[order(enrich$p_value, enrich$term_id), ]
} else enrich <- data.frame()
write_tsv(enrich, file.path(res_dir, "gate13_gprofiler_enrichment.tsv"))

# -----------------------------------------------------------------------------
# Published-prototype conditional figures F04, F05, F06, F07, F08
# -----------------------------------------------------------------------------
generated_f04 <- FALSE
f04_drug <- NA_character_
for (drug in candidates$display_name) {
  ss <- target_source_summary[target_source_summary$candidate == drug & target_source_summary$n_genes > 0, ]
  if (nrow(ss) >= 3L) { f04_drug <- drug; break }
}
if (!is.na(f04_drug)) {
  ss <- target_source_summary[target_source_summary$candidate == f04_drug & target_source_summary$n_genes > 0, ]
  ss <- ss[seq_len(min(3L, nrow(ss))), ]
  sets <- lapply(ss$genes, function(x) if (nzchar(x)) strsplit(x, ";", fixed = TRUE)[[1]] else character())
  names(sets) <- ss$source
  A <- sets[[1]]; B <- sets[[2]]; C <- sets[[3]]
  abc <- Reduce(intersect, sets)
  ab <- setdiff(intersect(A, B), C); ac <- setdiff(intersect(A, C), B); bc <- setdiff(intersect(B, C), A)
  ao <- setdiff(A, union(B, C)); bo <- setdiff(B, union(A, C)); co <- setdiff(C, union(A, B))
  draw3 <- function(path, raster = FALSE) {
    if (raster) png(path, width = 7, height = 7, units = "in", res = 320) else pdf(path, width = 7, height = 7, useDingbats = FALSE)
    plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1), asp = 1)
    symbols(c(0.39, 0.61, 0.50), c(0.58, 0.58, 0.39), circles = rep(0.28, 3), inches = FALSE,
            bg = adjustcolor(c(pcol[["AU2026_multivenn_salmon"]], pcol[["AU2026_multivenn_blue"]], pcol[["AU2026_multivenn_green"]]), 0.50),
            fg = c(pcol[["AU2026_multivenn_salmon"]], pcol[["AU2026_multivenn_blue"]], pcol[["AU2026_multivenn_green"]]), add = TRUE)
    text(0.25, 0.63, length(ao)); text(0.75, 0.63, length(bo)); text(0.50, 0.20, length(co))
    text(0.50, 0.66, length(ab)); text(0.38, 0.43, length(ac)); text(0.62, 0.43, length(bc)); text(0.50, 0.51, length(abc), font = 2)
    text(0.18, 0.88, names(sets)[1], cex = 0.9); text(0.82, 0.88, names(sets)[2], cex = 0.9); text(0.50, 0.05, names(sets)[3], cex = 0.9)
    title(main = paste0(f04_drug, ": target-source intersection"))
    dev.off()
  }
  draw3(file.path(fig_dir, "G13_F04_target_multivenn.pdf"), FALSE)
  draw3(file.path(fig_dir, "G13_F04_target_multivenn.png"), TRUE)
  generated_f04 <- TRUE
}

# Rebuild F05 with exact target-source edges plus direct perturbational opposite-DE edges.
overlap <- read.delim(file.path(res_dir, "gate13_deg_overlap_genes.tsv"), check.names = FALSE)
target_edges <- unique(data.frame(from = all_targets$candidate, to = all_targets$gene_symbol,
                                  evidence = all_targets$evidence_type, source = all_targets$source))
rev_edges <- unique(data.frame(from = overlap$candidate[overlap$directional_relation == "opposite"],
                               to = overlap$gene_symbol[overlap$directional_relation == "opposite"],
                               evidence = "opposite_DE_overlap", source = "direct_perturbation"))
drug_edges <- unique(rbind(target_edges, rev_edges))
write_tsv(drug_edges, file.path(res_dir, "gate13_drug_gene_evidence_edges_final.tsv"))
if (nrow(drug_edges) >= 5L && length(unique(drug_edges$to)) >= 5L) {
  gd <- graph_from_data_frame(drug_edges[, c("from", "to")], directed = FALSE)
  dg <- degree(gd); drugs <- V(gd)$name %in% unique(drug_edges$from)
  cols <- colorRampPalette(c(pcol[["AU2026_network_low"]], pcol[["AU2026_network_mid"]], pcol[["AU2026_network_high"]]))(100)
  ci <- as.integer(cut(dg, breaks = 100, include.lowest = TRUE))
  lay <- matrix(0, nrow = vcount(gd), ncol = 2, dimnames = list(V(gd)$name, NULL))
  gene_vertices <- V(gd)$name[!drugs]
  a <- seq(0, 2 * pi, length.out = length(gene_vertices) + 1L)[-1L]
  lay[gene_vertices, ] <- cbind(cos(a), sin(a))
  drug_vertices <- V(gd)$name[drugs]
  da <- seq(pi / 2, pi / 2 + 2 * pi, length.out = length(drug_vertices) + 1L)[-1L]
  lay[drug_vertices, ] <- 0.15 * cbind(cos(da), sin(da))
  vlabs <- V(gd)$name
  vlabs[vlabs == "Sepantronium bromide"] <- "YM-155"
  draw_f05 <- function(path, raster = FALSE) {
    if (raster) png(path, width = 10, height = 10, units = "in", res = 320) else pdf(path, width = 10, height = 10, useDingbats = FALSE)
    plot(gd, layout = lay, rescale = FALSE, xlim = c(-1.16, 1.16), ylim = c(-1.16, 1.16),
         vertex.color = ifelse(drugs, pcol[["AU2026_network_high"]], cols[ci]),
         vertex.size = ifelse(drugs, 11, 3.5 + 1.2 * log1p(dg)), vertex.label = vlabs,
         vertex.label.cex = ifelse(drugs, 0.58, 0.30),
         vertex.label.color = pcol[["AU2026_text"]], vertex.frame.color = pcol[["AU2026_canvas"]],
         edge.color = adjustcolor(pcol[["AU2026_network_edge"]], 0.30), edge.width = 0.5,
         main = "Drug-gene evidence network")
    dev.off()
  }
  draw_f05(file.path(fig_dir, "G13_F05_drug_gene_network.pdf"), FALSE)
  draw_f05(file.path(fig_dir, "G13_F05_drug_gene_network.png"), TRUE)
}

generated_f06 <- nrow(string_edges) >= 5L && length(unique(c(string_edges$preferredName_A, string_edges$preferredName_B))) >= 5L
if (generated_f06) {
  gs <- graph_from_data_frame(string_edges[, c("preferredName_A", "preferredName_B", "score")], directed = FALSE)
  ds <- degree(gs)
  cols <- colorRampPalette(c(pcol[["AU2026_network_low"]], pcol[["AU2026_network_mid"]], pcol[["AU2026_network_high"]]))(100)
  ci <- as.integer(cut(ds, breaks = 100, include.lowest = TRUE))
  draw_f06 <- function(path, raster = FALSE) {
    if (raster) png(path, width = 10, height = 10, units = "in", res = 320) else pdf(path, width = 10, height = 10, useDingbats = FALSE)
    plot(gs, layout = layout_in_circle(gs), vertex.color = cols[ci], vertex.size = 4 + 1.6 * log1p(ds),
         vertex.label.cex = 0.42, vertex.label.color = pcol[["AU2026_text"]], vertex.frame.color = pcol[["AU2026_canvas"]],
         edge.color = adjustcolor(pcol[["AU2026_network_edge"]], 0.35), edge.width = 0.5 + 1.3 * E(gs)$score,
         main = paste0("STRING ", string_ver$string_version, " high-confidence PPI"))
    dev.off()
  }
  draw_f06(file.path(fig_dir, "G13_F06_STRING_PPI.pdf"), FALSE)
  draw_f06(file.path(fig_dir, "G13_F06_STRING_PPI.png"), TRUE)
}

generated_f07 <- nrow(enrich) && any(enrich$significant)
if (generated_f07) {
  top <- head(enrich[enrich$significant, ], 10)
  top$term_name <- factor(top$term_name, levels = rev(top$term_name))
  top$gene_ratio <- top$intersection_size / top$query_size
  p7 <- ggplot(top, aes(x = gene_ratio, y = term_name, size = intersection_size, color = -log10(p_value))) +
    geom_point() +
    scale_color_gradientn(colors = c(pcol[["AU2026_enrich_low"]], pcol[["AU2026_enrich_mid"]], pcol[["AU2026_enrich_high"]])) +
    scale_size_continuous(range = c(3, 10)) + theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(), axis.title.y = element_blank()) +
    labs(x = "Gene ratio", color = expression(-log[10](g:SCS)), size = "Count", title = "Network-gene functional enrichment")
  ggsave(file.path(fig_dir, "G13_F07_enrichment_bubble.pdf"), p7, width = 9, height = 5.8, device = cairo_pdf)
  png(file.path(fig_dir, "G13_F07_enrichment_bubble.png"), width = 9, height = 5.8, units = "in", res = 320); print(p7); dev.off()
}

coexpr <- if (nrow(string_edges) && "ascore" %in% colnames(string_edges)) string_edges[string_edges$ascore > 0, ] else data.frame()
top_fun <- if (generated_f07) head(enrich[enrich$significant, ], 3) else data.frame()
generated_f08 <- nrow(coexpr) >= 5L && nrow(top_fun) >= 1L
if (generated_f08) {
  gf <- graph_from_data_frame(coexpr[, c("preferredName_A", "preferredName_B")], directed = FALSE)
  fun_cols <- c(pcol[["AU2026_function_red"]], pcol[["AU2026_function_purple"]], pcol[["AU2026_function_teal"]])
  memberships <- lapply(top_fun$intersection_genes, function(x) strsplit(x, ";", fixed = TRUE)[[1]])
  node_col <- rep("#4F4F4F", vcount(gf))
  for (k in rev(seq_along(memberships))) node_col[V(gf)$name %in% memberships[[k]]] <- fun_cols[k]
  draw_f08 <- function(path, raster = FALSE) {
    if (raster) png(path, width = 10, height = 10, units = "in", res = 320) else pdf(path, width = 10, height = 10, useDingbats = FALSE)
    plot(gf, layout = layout_in_circle(gf), vertex.color = node_col, vertex.size = 8,
         vertex.label.cex = 0.48, vertex.label.color = pcol[["AU2026_text"]], vertex.frame.color = pcol[["AU2026_canvas"]],
         edge.color = adjustcolor(pcol[["AU2026_function_coexpression"]], 0.55), edge.width = 1.4,
         main = "Functional coexpression network")
    legend("bottom", legend = substr(top_fun$term_name, 1, 55), fill = fun_cols[seq_len(nrow(top_fun))],
           border = NA, bty = "n", cex = 0.55, ncol = 1)
    dev.off()
  }
  draw_f08(file.path(fig_dir, "G13_F08_functional_coexpression_network.pdf"), FALSE)
  draw_f08(file.path(fig_dir, "G13_F08_functional_coexpression_network.png"), TRUE)
}

figure_status <- data.frame(
  figure_id = c("G13_F01", "G13_F02", "G13_F03", "G13_F04", "G13_F05", "G13_F06", "G13_F07", "G13_F08"),
  status = c("GENERATED", "GENERATED", "GENERATED", if (generated_f04) "GENERATED" else "NOT_GENERATED_BY_CONTRACT",
             if (nrow(drug_edges) >= 5L) "GENERATED" else "NOT_GENERATED_BY_CONTRACT",
             if (generated_f06) "GENERATED" else "NOT_GENERATED_BY_CONTRACT",
             if (generated_f07) "GENERATED" else "NOT_GENERATED_BY_CONTRACT",
             if (generated_f08) "GENERATED" else "NOT_GENERATED_BY_CONTRACT"),
  reason = c("Seven locked DEG overlap panels", "Frozen core-12 measured", "All coverage-eligible arms displayed; only Sangivamycin has both arms",
             if (generated_f04) paste0("At least three populated sources for ", f04_drug) else "No candidate had three populated gene-level target sources",
             paste(nrow(drug_edges), "evidence edges"), paste(nrow(string_edges), "STRING score>=0.700 edges"),
             paste(sum(enrich$significant), "g:SCS-significant terms"), paste(nrow(coexpr), "STRING coexpression-channel edges"))
)
write_tsv(figure_status, file.path(res_dir, "gate13_figure_status.tsv"))

cat("Gate13 network API stage complete\n")
print(identity_df)
cat("ChEMBL mechanisms:", nrow(mechanism_df), "stringent bioactivities:", nrow(activity_df), "\n")
print(target_source_summary)
cat("STRING version:", string_ver$string_version, "edges:", nrow(string_edges), "\n")
cat("g:Profiler significant terms:", if (nrow(enrich)) sum(enrich$significant) else 0, "\n")
print(figure_status)
