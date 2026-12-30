##' semantic similarity between two MeSH term vectors
##'
##' 
##' @title meshSim
##' @param meshID1 MeSH term vector 
##' @param meshID2 MeSH term vector 
##' @param measure one of "Wang", "Resnik", "Rel", "Jiang" and "Lin"
##' @param semData annotation data for semantic measurement, output by meshdata function 
##' @return score matrix
##' @importFrom GOSemSim termSim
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
##' meshSim("D000009", "D009130", semData=hsamd, measure="Resnik")
##' @author Guangchuang Yu \url{https://guangchuangyu.github.io}
meshSim <- function(meshID1,
                    meshID2,
                    measure = "Wang",
                    semData) {
    get_mesh_env()

    m <- length(meshID1)
    n <- length(meshID2)
    if (m == 0L || n == 0L) {
        return(matrix(numeric(0), nrow = m, ncol = n,
                      dimnames = list(meshID1, meshID2)))
    }

    valid1 <- !is.na(meshID1) & nzchar(as.character(meshID1))
    valid2 <- !is.na(meshID2) & nzchar(as.character(meshID2))
    if (!any(valid1) || !any(valid2)) {
        if (m == 1L && n == 1L) return(NA_real_)
        return(matrix(NA_real_, nrow = m, ncol = n,
                      dimnames = list(meshID1, meshID2)))
    }

    if (all(valid1) && all(valid2)) {
        scores <- termSim(as.character(meshID1), as.character(meshID2), semData, measure)
    } else {
        scores <- matrix(NA_real_, nrow = m, ncol = n,
                         dimnames = list(meshID1, meshID2))
        sub_scores <- termSim(
            as.character(meshID1[valid1]),
            as.character(meshID2[valid2]),
            semData,
            measure
        )
        scores[valid1, valid2] <- sub_scores
    }

    if (is.matrix(scores) && nrow(scores) == 1L && ncol(scores) == 1L) {
        scores <- as.numeric(scores)
    }
    return(scores)
}

