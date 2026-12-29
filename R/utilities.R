.initial <- function() {
    ## .meshesEnv is attached to the global environment because GOSemSim's
    ## WangMethod reads it there (cross-package contract); everything else
    ## must live inside this environment, never in the user's global env
    pos <- 1
    envir <- as.environment(pos)
    assign(".meshesEnv", new.env(parent = emptyenv()), envir = envir)
    .meshesEnv <- get(".meshesEnv", envir = .GlobalEnv)
    ## load the bundled table straight into the package environment: the old
    ## data()-into-globalenv-then-rm dance overwrote (and removed) a user
    ## variable of the same name
    utils::data("meshtbl", package = "meshes", envir = .meshesEnv)
}

.mesh_categories <- c("A", "B", "C", "D", "E", "F", "G", "H", "I", "J",
                      "K", "L", "M", "N", "V", "Z")

check_mesh_category <- function(category) {
    category <- toupper(category)
    if (!all(category %in% .mesh_categories)) {
        stop("please check your 'category' parameter...", call. = FALSE)
    }
    category
}

##' Get the MeSH tree relation table
##'
##' The table lists, for every MeSH descriptor in the bundled tree, one row
##' per (meshID, ancestor, Ontology) triple. It is the relation table used
##' by the semantic similarity measures.
##'
##' @title mesh_tree
##' @return A data.frame with columns \code{meshID}, \code{parent} and
##'   \code{Ontology}.
##' @export
##' @author Guangchuang Yu
mesh_tree <- function() {
    get("meshtbl", envir = get_mesh_env())
}

##' construct annoData for semantic measurement
##'
##' 
##' @title meshdata
##' @param MeSHDb MeSHDb package 
##' @param database one of supported database
##' @param category one of supported category
##' @param computeIC logical value
##' @return a GOSemSimDATA object
##' @importFrom AnnotationDbi metadata
##' @importFrom AnnotationDbi keys
##' @importFrom methods new
##' @importClassesFrom GOSemSim GOSemSimDATA
##' @export
##' @examples
##' \dontrun{
##' library(meshes)
##' library(AnnotationHub)
##' ah <- AnnotationHub()
##' qr_hsa <- query(ah, c("MeSHDb", "Homo sapiens"))
##' ## inspect qr_hsa and select the organism-specific MeSHDb resource
##' filepath_hsa <- qr_hsa[[1]]
##' db <- MeSHDbi::MeSHDb(filepath_hsa)
##' hsamd <- meshdata(db, category='A', computeIC=T, database="gendoo")
##' }
##' @author Guangchuang Yu 
meshdata <- function(MeSHDb=NULL, database, category, computeIC = FALSE) {
    category <- check_mesh_category(category)
    if (is.null(MeSHDb)) {
        return(new("GOSemSimDATA",
                   ont = category))
    }

    check_MeSHDb(MeSHDb)

    # MeSHDb <- load_OrgDb(MeSHDb)
    SOURCEDB <- keys(MeSHDb, keytype="SOURCEDB")
    if (!database %in% SOURCEDB) {
        msg <- paste0("supported database is/are '", paste(SOURCEDB, collapse='/'), "', input parameter not matched...")
        stop(msg)
    }
    
    kk <- as.character(keys(MeSHDb, keytype="GENEID"))

    ## select by SOURCEDB directly: fetching all genes and filtering in R
    ## pulls the whole annotation table through the DBI layer, while the
    ## query below lets SQLite do the filtering
    meshAnno <- select(MeSHDb, keys=database, keytype="SOURCEDB",
                       columns = c("GENEID", "MESHCATEGORY", "MESHID", "SOURCEDB"))
    meshAnno <- meshAnno[meshAnno$SOURCEDB %in% database, , drop = FALSE]
    meshAnno <- meshAnno[meshAnno$MESHCATEGORY %in% category, , drop = FALSE]
    meshAnno <- meshAnno[!is.na(meshAnno$GENEID) & !is.na(meshAnno$MESHID), , drop = FALSE]
    meshAnno <- unique(meshAnno)

    res <- new("GOSemSimDATA",
               keys = kk,
               ont = category,
               geneAnno = meshAnno,
               metadata = metadata(MeSHDb)
               )
    
    if (computeIC) {
        res@IC = computeIC(meshAnno, category)
    }
    
    return(res)
}

## @importFrom MeSH.AOR.db MeSH.AOR.db
##' @importFrom AnnotationDbi select
computeIC <- function(meshAnno, category) {
    category <- check_mesh_category(category)
    .meshesEnv <- get_mesh_env()
    meshtbl <- get("meshtbl", envir = .meshesEnv, inherits = FALSE)
    sub_tbl <- meshtbl[meshtbl$Ontology %in% category, , drop = FALSE]

    meshterms <- meshAnno$MESHID[!is.na(meshAnno$MESHID)]
    meshcount <- table(meshterms)
    meshname <- names(meshcount)
    meshcount <- as.numeric(meshcount)
    names(meshcount) <- meshname

    ## Include both meshtbl$meshID and meshtbl$parent so depth-1 MeSH tree
    ## roots (e.g. D009420 in Category A, which own zero rows in meshtbl$meshID
    ## and appear only in meshtbl$parent) receive finite IC values when
    ## annotated directly or via descendants.
    meshids <- unique(c(sub_tbl$meshID, sub_tbl$parent))
    meshids <- meshids[!is.na(meshids) & nzchar(meshids)]

    ## A term's frequency is the number of genes annotated on itself and on
    ## all its offsprings. Instead of collecting the offsprings of every term
    ## in the category, propagate the count of each annotated term (at most
    ## a few thousand) up to all of its unique ancestors; on the MeSH DAG,
    ## i is an ancestor of t if and only if t is an offspring of i, so both
    ## directions visit exactly the same (term, ancestor) pairs, but this
    ## way only annotated terms are traversed.
    parents <- get_mesh_parents()
    anc <- parents[meshname]
    anc_len <- lengths(anc)
    if (sum(anc_len) > 0L) {
        anc_ids <- unlist(anc, use.names = FALSE)
        add_vals <- rep.int(meshcount, anc_len)
        add_mat <- rowsum(add_vals, anc_ids, reorder = FALSE)
        add <- as.numeric(add_mat[, 1L])
        names(add) <- rownames(add_mat)
    } else {
        add <- numeric(0)
    }

    ## Zero-initialize direct counts before adding descendant counts so
    ## internal ancestors without direct annotations accumulate offspring
    ## counts cleanly instead of propagating NA + positive_count == NA.
    ## Terms with zero total (direct + offspring) annotations keep NA IC.
    cnt <- numeric(length(meshids))
    names(cnt) <- meshids
    direct_pos <- match(meshname, meshids)
    direct_keep <- !is.na(direct_pos)
    cnt[direct_pos[direct_keep]] <- meshcount[direct_keep]

    pos <- match(names(add), meshids)
    keep <- !is.na(pos)
    cnt[pos[keep]] <- cnt[pos[keep]] + add[keep]

    total_cnt <- sum(meshcount)
    IC <- rep(NA_real_, length(meshids))
    names(IC) <- meshids
    if (total_cnt <= 0) {
        return(IC)
    }

    pos_cnt <- cnt > 0
    IC[pos_cnt] <- -log(cnt[pos_cnt] / total_cnt)
    return(IC)
}

check_MeSHDb <- function(MeSHDb) {
    expected <- c("GENEID", "MESHCATEGORY", "MESHID", "SOURCEDB")
    keytypes <- tryCatch(
        AnnotationDbi::keytypes(MeSHDb),
        error = function(e) e
    )

    if (inherits(keytypes, "error") || !all(expected %in% keytypes)) {
        msg <- paste0(
            "`MeSHDb` should be an organism-specific MeSHDb annotation ",
            "database containing a DATA table with columns: ",
            paste(expected, collapse = ", "), ". ",
            "When using AnnotationHub, inspect the query result and select ",
            "the organism-specific MeSHDb resource instead of assuming the ",
            "first result is suitable."
        )
        if (inherits(keytypes, "error")) {
            msg <- paste0(msg, " Original error: ", conditionMessage(keytypes))
        }
        stop(msg, call. = FALSE)
    }

    invisible(TRUE)
}

getAncestors <- function(meshID) {
    if (length(meshID) == 0L) return(character(0))
    valid_ids <- as.character(meshID[!is.na(meshID)])
    if (length(valid_ids) == 0L) return(character(0))
    parents <- get_mesh_parents()
    ## meshtbl stores the FULL ancestor relation (transitive closure), so one
    ## lookup yields all ancestors of a term; terms without rows (tree-root
    ## descriptors such as D009420, or IDs absent from the current release)
    ## have no ancestors and return an empty vector. NULL would crash the
    ## compiled IC code in GOSemSim, which requires a string vector per term.
    anc <- parents[valid_ids]
    res <- unlist(anc, use.names = FALSE)
    if (is.null(res)) character(0) else unique(res)
}

get_mesh_parents <- function() {
    .meshesEnv <- get_mesh_env()
    if (!exists("mesh_parents", envir = .meshesEnv, inherits = FALSE)) {
        meshtbl <- get("meshtbl", envir = .meshesEnv, inherits = FALSE)
        raw_parents <- split(meshtbl$parent, meshtbl$meshID)
        assign("mesh_parents", lapply(raw_parents, unique), envir = .meshesEnv)
    }
    get("mesh_parents", envir = .meshesEnv, inherits = FALSE)
}



get_mesh_term_names <- function(MeSHDb, mesh_ids) {
    mesh_ids <- unique(as.character(mesh_ids))
    if (!length(mesh_ids)) {
        return(data.frame(MESHID = character(), MESHTERM = character(),
                          stringsAsFactors = FALSE))
    }

    available <- tryCatch(
        AnnotationDbi::columns(MeSHDb),
        error = function(e) character()
    )

    if ("MESHTERM" %in% available) {
        res <- AnnotationDbi::select(
            MeSHDb,
            keys = mesh_ids,
            columns = c("MESHID", "MESHTERM"),
            keytype = "MESHID"
        )
        res <- res[!duplicated(res$MESHID), c("MESHID", "MESHTERM"),
                   drop = FALSE]
        res$MESHID <- as.character(res$MESHID)
        res$MESHTERM <- as.character(res$MESHTERM)
        res <- res[match(mesh_ids, res$MESHID), , drop = FALSE]
        ## IDs the database does not know (e.g. terms added after the db was
        ## built) would otherwise fall out of the table with an NA name; fall
        ## back to the ID itself, same as the bundled-map branch below.
        missing <- is.na(res$MESHTERM)
        res$MESHID[missing] <- mesh_ids[missing]
        res$MESHTERM[missing] <- mesh_ids[missing]
        return(res)
    }

    ## Since the current AnnotationHub MeSHDb schema contains only the
    ## gene-to-MeSH correspondence, use the versioned NLM descriptor map
    ## bundled with meshes for stable, offline term names.
    .meshesEnv <- get_mesh_env()
    if (!exists("meshterms", envir = .meshesEnv, inherits = FALSE)) {
        utils::data("meshterms", package = "meshes", envir = .meshesEnv)
    }
    meshterms <- get("meshterms", envir = .meshesEnv, inherits = FALSE)
    res <- meshterms[match(mesh_ids, meshterms$MESHID),
                     c("MESHID", "MESHTERM"), drop = FALSE]
    res$MESHID <- mesh_ids
    missing <- is.na(res$MESHTERM) | !nzchar(res$MESHTERM)
    if (any(missing)) {
        ## Preserve a usable gene-set object for future descriptor additions
        ## that are newer than the bundled NLM release.
        res$MESHTERM[missing] <- res$MESHID[missing]
        warning(sum(missing), " MeSH IDs have no bundled descriptor name; ",
                "using the MeSH ID as the term label.", call. = FALSE)
    }
    res
}


#' Get the current organism-specific MeSHDb from AnnotationHub
#'
#' @param meshdbVersion optional AnnotationHub release/tag to select
#' @noRd
get_meshdb <- function(meshdbVersion = NULL) {
    .meshesEnv <- get_mesh_env()
    if (exists("meshdb", envir = .meshesEnv, inherits = FALSE) &&
        exists("meshdbVersion", envir = .meshesEnv, inherits = FALSE)) {
        meshdbVersion2 <- get("meshdbVersion", envir = .meshesEnv)
        if (identical(meshdbVersion, meshdbVersion2)) {
            return(get("meshdb", envir = .meshesEnv))
        }
    }

    ah <- AnnotationHub::AnnotationHub()
    query_terms <- c("MeSHDb", "Homo sapiens")
    if (!is.null(meshdbVersion)) {
        query_terms <- c(query_terms, meshdbVersion)
    }
    records <- AnnotationHub::query(ah, query_terms)
    if (!length(records)) {
        stop("No human MeSHDb record matched the requested release.",
             call. = FALSE)
    }

    dates <- as.Date(records$rdatadateadded)
    record_index <- if (all(is.na(dates))) length(records) else which.max(dates)
    meshdb <- MeSHDbi::MeSHDb(records[[record_index]])
    assign("meshdb", meshdb, envir = .meshesEnv)
    assign("meshdbVersion", meshdbVersion, envir = .meshesEnv)
    meshdb
}


get_mesh_env <- function () {
    if (!exists(".meshesEnv", envir = .GlobalEnv, inherits = FALSE)) {
        .initial()
    }
    get(".meshesEnv", envir = .GlobalEnv, inherits = FALSE)
}


