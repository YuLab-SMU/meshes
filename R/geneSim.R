##' semantic similarity between two gene vector
##'
##'
##' @title geneSim
##' @param geneID1 gene ID vector
##' @param geneID2 gene ID vector
##' @param measure one of "Wang", "Resnik", "Rel", "Jiang" and "Lin"
##' @param combine One of "max", "avg", "rcmax", "BMA" methods, for combining semantic similarity scores of multiple DO terms associated with gene/protein.
##' @param semData gene annotation data for semantic measurement
##' @importFrom GOSemSim combineScores
##' @return score matrix
##' @export
##' @examples
##' ## library(meshes)
##' ## library(AnnotationHub)
##' ## ah <- AnnotationHub()
##' ## qr_hsa <- query(ah, c("MeSHDb", "Homo sapiens"))
##' ## ## inspect qr_hsa and select the organism-specific MeSHDb resource
##' ## filepath_hsa <- qr_hsa[[1]]
##' ## db <- MeSHDbi::MeSHDb(filepath_hsa)
##' ## hsamd <- meshdata(db, category='A', computeIC=T, database="gendoo")
##' data(hsamd)
##' geneSim("241", "251", semData=hsamd, measure="Wang", combine="BMA")
##' @author Guangchuang Yu
geneSim <- function(geneID1,
                    geneID2=NULL,
                    measure="Wang",
                    combine="BMA",
                    semData) {

    get_mesh_env()

    g1_chr <- as.character(geneID1)
    symmetric <- is.null(geneID2) ||
        (length(g1_chr) == length(geneID2) &&
         identical(g1_chr, as.character(geneID2)))
    if (is.null(geneID2)) {
        geneID2 <- geneID1
    }
    g2_chr <- as.character(geneID2)

    m <- length(geneID1)
    n <- length(geneID2)
    if (m == 0L || n == 0L) {
        return(matrix(numeric(0), nrow = m, ncol = n,
                      dimnames = list(geneID1, geneID2)))
    }

    u_genes <- unique(c(g1_chr[!is.na(g1_chr)], g2_chr[!is.na(g2_chr)]))
    meshids <- gene2MeSHIndex(semData, genes = u_genes)
    meshid1 <- gene2MeSHList(g1_chr, meshids)
    meshid2 <- if (symmetric) meshid1 else gene2MeSHList(g2_chr, meshids)

    scores <- matrix(NA_real_, nrow = m, ncol = n)
    rownames(scores) <- geneID1
    colnames(scores) <- geneID2

    valid1 <- which(lengths(meshid1) > 0L)
    valid2 <- if (symmetric) valid1 else which(lengths(meshid2) > 0L)

    if (length(valid1) > 0L && length(valid2) > 0L) {
        u_m1 <- unique(unlist(meshid1[valid1], use.names = FALSE))
        u_m2 <- if (symmetric) u_m1 else unique(unlist(meshid2[valid2], use.names = FALSE))
        tmat <- termSim(u_m1, u_m2, semData, measure)
        if (!is.matrix(tmat)) {
            tmat <- matrix(tmat, nrow = length(u_m1), ncol = length(u_m2),
                           dimnames = list(u_m1, u_m2))
        }
        idx1 <- lapply(meshid1, match, table = u_m1)
        idx2 <- if (symmetric) idx1 else lapply(meshid2, match, table = u_m2)

        for (ii in seq_along(valid1)) {
            i <- valid1[ii]
            r_idx <- idx1[[i]]
            j_pool <- if (symmetric) valid1[seq_len(ii)] else valid2
            for (j in j_pool) {
                val <- combineScores(tmat[r_idx, idx2[[j]], drop = FALSE], combine)
                scores[i, j] <- val
                if (symmetric && i != j) {
                    scores[j, i] <- val
                }
            }
        }
    }

    if (nrow(scores) == 1L && ncol(scores) == 1L) {
        scores <- as.numeric(scores)
    }
    return(scores)
}


gene2MeSH <- function(geneID, semData) {
    meshAnno <- semData@geneAnno
    res <- meshAnno[meshAnno$GENEID == as.character(geneID), "MESHID"]
    res[!is.na(res)]
}

gene2MeSHIndex <- function(semData, genes = NULL) {
    meshAnno <- semData@geneAnno
    if (!is.null(genes)) {
        meshAnno <- meshAnno[meshAnno$GENEID %in% genes, , drop = FALSE]
    }
    keep <- !is.na(meshAnno$GENEID) & !is.na(meshAnno$MESHID) &
        nzchar(as.character(meshAnno$MESHID))
    if (!all(keep)) {
        meshAnno <- meshAnno[keep, , drop = FALSE]
    }
    if (nrow(meshAnno) == 0L) {
        return(list())
    }
    split(as.character(meshAnno$MESHID), as.character(meshAnno$GENEID))
}

gene2MeSHList <- function(geneID, meshids) {
    gid <- as.character(geneID)
    res <- unname(meshids[gid])
    if (anyNA(gid)) {
        res[is.na(gid)] <- list(NULL)
    }
    res
}
