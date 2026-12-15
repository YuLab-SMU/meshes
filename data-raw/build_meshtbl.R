## Rebuild data/meshtbl.rda from the annual NLM MeSH descriptor release.
## Update the URL each year, then review the row count and package checks.
##
## meshtbl stores the FULL ancestor relation of the MeSH trees (transitive
## closure of the parent relation), one row per (meshID, parent, Ontology)
## pair: the historical table built from MeSH.PCR.db had 164,135 rows for
## 27,771 terms (~5.9 ancestors per term), which only matches the closure,
## not the ~1.5 direct parents per term. getAncestors() and Wang's method
## read this table as "all ancestors in one hop", so the closure shape is a
## package contract, not an implementation detail. Ontology is the category
## letter of the tree number path the edge was read from. A term sitting
## directly under a category root (e.g. A01 "Body Regions") has no row of
## its own and only ever appears in `parent`: the category root is not a
## descriptor, and "no rows" is how getAncestors() encodes "no ancestors".
## Rebuild requires network access only when MESH_DESC_GZ is unset.

url <- "https://nlmpubs.nlm.nih.gov/projects/mesh/MESH_FILES/xmlmesh/desc2026.gz"
local <- Sys.getenv("MESH_DESC_GZ", unset = "")
tmp <- if (nzchar(local) && file.exists(local)) local else {
    t <- tempfile(fileext = ".gz")
    download.file(url, t, mode = "wb", quiet = TRUE)
    t
}

xml <- xml2::read_xml(gzfile(tmp))
tns <- xml2::xml_find_all(xml, ".//DescriptorRecord/TreeNumberList/TreeNumber")
tn <- xml2::xml_text(tns)
ui <- xml2::xml_text(xml2::xml_find_first(tns, "./ancestor::DescriptorRecord/DescriptorUI"))
## a handful of supplemental concept records can share one tree number (e.g.
## D047991/D048013); empty TreeNumber elements yield NA and are dropped
keep <- !is.na(tn) & nzchar(tn)
tn <- tn[keep]
ui <- ui[keep]
## each non-NA tree number belongs to exactly one descriptor
stopifnot(!anyNA(ui))
## a handful of supplemental concept records (D047991/D048013) share tree
## numbers; keeping both makes the parent relation cyclic (a record's parent
## tree number resolves back to itself), so keep the first owner per tree
## number
fd <- !duplicated(tn)
tn <- tn[fd]
ui <- ui[fd]

## tree numbers without a dot (e.g. "A01") hang directly off the category
## root, which is not a descriptor: those edges are not representable and are
## intentionally omitted (see above).
## for the closure, a term's ancestors are read off ALL of its tree paths:
## walking the direct parent relation (each tree number's parent is the same
## path minus its last component) transitively also picks up the ancestors of
## multi-tree intermediate terms on their other paths, which matches the
## historical table (95.6% row agreement on a 100-term sample against the
## 2026 trees; a per-path-prefix union only agrees on 72.6%).
dotted <- grepl("\\.", tn)
child <- ui[dotted]                     # depth >= 2 descriptors
parent <- ui[match(sub("\\.[^.]+$", "", tn[dotted]), tn)]
edge_ont <- substr(tn[dotted], 1, 1)    # category letter of the path the edge sits on
pars <- split(parent, child)            # child -> direct parents
eidx <- split(seq_along(child), child)  # child -> row indices of its direct edges
keys <- names(pars)
## iterative closure, one layer per "all parents resolved" frontier: words
## are reachable through the parents of any of their tree numbers, so the
## word-level ancestor chains are far too deep for R recursion. Each closure
## edge inherits the category letters of the direct edge(s) it was reached
## through; one row per unique (meshID, ancestor, category).
resolved <- new.env(parent = emptyenv())
## depth-1 descriptors (one-component tree numbers such as "A01") never
## appear as children: they have no ancestors and must count as resolved,
## else their children never clear the frontier test
rootwords <- setdiff(unique(parent), keys)
for (p in rootwords) assign(p, character(0), envir = resolved)
done <- rootwords
repeat {
    cand <- setdiff(keys, done)
    if (!length(cand)) break
    ok <- cand[vapply(cand, function(x) all(pars[[x]] %in% done), logical(1))]
    stopifnot(length(ok) > 0)   # word-level graph must be acyclic
    for (x in ok) {
        idx <- eidx[[x]]
        acc <- paste(parent[idx], edge_ont[idx], sep = "|")
        for (p in pars[[x]]) acc <- c(acc, get(p, envir = resolved))
        assign(x, unique(acc), envir = resolved)
    }
    done <- c(done, ok)
}
cl <- lapply(keys, function(x) get(x, envir = resolved))
nrep <- lengths(cl)
meshtbl <- data.frame(
    meshID = rep(keys, nrep),
    parent = sub("\\|.*$", "", unlist(cl)),
    Ontology = sub("^.*\\|", "", unlist(cl)),
    stringsAsFactors = FALSE
)
meshtbl <- unique(meshtbl)
meshtbl <- meshtbl[order(meshtbl$meshID, meshtbl$parent, meshtbl$Ontology), ]
row.names(meshtbl) <- NULL

stopifnot(
    nrow(meshtbl) > 150000,
    length(unique(meshtbl$meshID)) > 27000,
    !any(meshtbl$meshID == meshtbl$parent),
    !anyNA(meshtbl$parent),
    !anyDuplicated(meshtbl[, c("meshID", "parent", "Ontology")]),
    all(meshtbl$Ontology %in% c("A","B","C","D","E","F","G","H","I","J","K","L","M","N","V","Z"))
)
save(meshtbl, file = "data/meshtbl.rda", compress = "xz")
