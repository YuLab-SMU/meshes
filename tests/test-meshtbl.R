## Regression guards for the bundled data. meshtbl is rebuilt annually from
## the NLM descriptor release (data-raw/build_meshtbl.R); these checks pin
## the structural contract that getAncestors() and GOSemSim's compiled IC
## code rely on.

meshtbl <- NULL
utils::data("meshtbl", package = "meshes", envir = environment())

stopifnot(
    is.data.frame(meshtbl),
    identical(names(meshtbl), c("meshID", "parent", "Ontology")),
    all(vapply(meshtbl, is.character, TRUE)),
    nrow(meshtbl) > 150000,
    length(unique(meshtbl$meshID)) > 27000,
    ## closure shape: ~6 ancestors per term, not the ~1.5 direct parents
    nrow(meshtbl) / length(unique(meshtbl$meshID)) > 4,
    ## no self loops, no missing parents, no duplicated triples
    !any(meshtbl$meshID == meshtbl$parent),
    !anyNA(meshtbl$parent),
    !anyDuplicated(meshtbl[, c("meshID", "parent", "Ontology")]),
    ## every term with rows carries a valid category letter
    all(meshtbl$Ontology %in% c("A","B","C","D","E","F","G","H","I","J",
                                "K","L","M","N","V","Z")),
    ## acyclic: Kahn's algorithm must drain the whole graph
    {
        pars <- split(meshtbl$parent, meshtbl$meshID)
        done <- setdiff(unique(meshtbl$parent), names(pars))  # no-parent words
        repeat {
            cand <- setdiff(names(pars), done)
            if (!length(cand)) break()
            ok <- cand[vapply(cand, function(x) all(pars[[x]] %in% done), TRUE)]
            if (!length(ok)) break()
            done <- c(done, ok)
        }
        all(names(pars) %in% done)
    }
)
rm(meshtbl)

## hsamd: the compiled IC code looks terms up by name, so every term in the
## IC vector must carry its name, and annotated terms inside the IC universe
## must have a finite IC (NA is reserved for terms without annotation).
## A handful of annotated terms from the older gendoo release are tree-root
## descriptors or deleted IDs and fall outside the current category-A tree;
## they keep the pre-existing NA semantics and are not expected in the IC.
hsamd <- NULL
utils::data("hsamd", package = "meshes", envir = environment())

stopifnot(
    inherits(hsamd, "GOSemSimDATA"),
    length(hsamd@IC) > 1500,
    !anyNA(names(hsamd@IC)),
    !anyDuplicated(names(hsamd@IC))
)
annotated <- unique(hsamd@geneAnno$MESHID)
inIC <- annotated[annotated %in% names(hsamd@IC)]
stopifnot(
    length(inIC) > 0.95 * length(annotated),
    all(is.finite(hsamd@IC[inIC]))
)
rm(hsamd, annotated, inIC)

## getAncestors() must always return a character vector: an empty one for
## terms without ancestors (tree-root descriptors, unknown IDs) and for an
## empty input, never NULL -- the compiled IC code in GOSemSim requires a
## string vector per term and crashed on NULL.
library(meshes)
stopifnot(
    identical(meshes:::getAncestors("D009420"), character(0)),     # tree-root descriptor
    identical(meshes:::getAncestors("D999999"), character(0)),     # unknown ID
    identical(meshes:::getAncestors(character(0)), character(0)),  # no input
    is.character(meshes:::getAncestors("D000005")),
    length(meshes:::getAncestors("D000005")) > 0
)

## mesh_tree() is the public accessor for the relation table (GOSemSim's
## Wang method reads it instead of the internal .meshesEnv object)
stopifnot(
    is.data.frame(meshes::mesh_tree()),
    identical(names(meshes::mesh_tree()), c("meshID", "parent", "Ontology")),
    nrow(meshes::mesh_tree()) > 150000
)

## category validation is shared by meshdata() and get_MeSH_data()
stopifnot(
    inherits(try(meshes::meshdata(NULL, database = "gendoo", category = "Q"),
                 silent = TRUE), "try-error")
)
