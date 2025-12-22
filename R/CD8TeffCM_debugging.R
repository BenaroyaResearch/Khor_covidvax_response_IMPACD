# 1) Did it create a flowSet?
class(flowSet)                # should include "flowSet"
length(flowSet)               # number of samples in this batch (should match nrow(samples_))
sampleNames(flowSet)          # should list the FCS basenames for the batch

# 2) Peek at one sample to be sure it parsed
flowSet[[1]]                  # should print a flowFrame summary
summary(flowSet[[1]])         # channel counts / ranges

# 3) Are the files exactly the ones you just pointed to?
head(samples_$transformedFcs) # spot-check a few absolute paths


gs_test <- GatingSet(flowSet)
class(gs_test)                # should include "GatingSet"
length(sampleNames(gs_test))  # should equal length(flowSet)


rt_from_rootPaths <- rootPaths$path[rootPaths$name == "CD8Teff/CentralMemory"]
if (!exists("root_target")) {
  root_target <- "/CD8Teff/CentralMemory"
}
identical(rt_from_rootPaths, root_target)

#identical(rt_from_rootPaths, root_target)
rt_from_rootPaths
root_target

##. --------------------------------------------------------------------------------- ran all the above 2nd
b1 <- as.character(min(design$batch, na.rm = TRUE))
before <- flowWorkspace::gs_get_pop_paths(gs[[b1]], path = "full")
# Now run JUST this call without try():
getRootPathTcells(root_target, gateListAll, gatesAll[[as.integer(b1)]], gs[[b1]])
after  <- flowWorkspace::gs_get_pop_paths(gs[[b1]], path = "full")
setdiff(after, before)  # what got added?

segments <- strsplit(rt_from_rootPaths, "/", fixed = TRUE)[[1]]
segments <- segments[nzchar(segments)]  # drop empty first
missing <- segments[!segments %in% gateListAll$node]
segments
missing  # should be character(0)


class(gs)
length(gs)
names(gs)                    # are there names like "1","2",... or no names at all?
sapply(gs, function(x) class(x)[1])  # each entry's class (should be "GatingSet")
which(vapply(gs, is.null, logical(1)))  # any NULL entries?


unique_batches <- sort(unique(design$batch))
unique_batches

# If gs has names, treat those as keys; otherwise, use positions
gs_keys <- if (length(names(gs))) names(gs) else as.character(seq_along(gs))
gs_keys

# Which design batches are **not** present as gs keys?
setdiff(as.character(unique_batches), gs_keys)

# Which gs entries don’t correspond to any design batch?
setdiff(gs_keys, as.character(unique_batches))


b1_num <- min(design$batch, na.rm = TRUE)  # numeric
b1_chr <- as.character(b1_num)

# What does each return?
is.null(gs[[b1_num]])
is.null(gs[[b1_chr]])

# Pick the first non-NULL element:
idx_first <- which(!vapply(gs, is.null, logical(1)))[1]
elem_name <- if (length(names(gs))) names(gs)[idx_first] else idx_first
elem_name
class(gs[[elem_name]])[1]

# Can we read its current paths?
flowWorkspace::gs_get_pop_paths(gs[[elem_name]], path = "full")[1:10]

# 1) Pick batch 1 and get the exact CentralMemory path (with Cd Removal/)
b <- 1
root_target <- rootPaths$path[rootPaths$name == "CD8Teff/CentralMemory"]
parent_path <- paste0("/", root_target)
cat("Root target:\n", root_target, "\n")

# 2) Build the CentralMemory path under "root" for gs[[1]] (no try/silent)
getRootPathTcells(root_target, gateListAll, gatesAll[[b]], gs[[b]])

# 3) Verify it now exists
paths <- flowWorkspace::gs_get_pop_paths(gs[[b]], path = "full")
cat("# of nodes now:", length(paths), "\n")
cat("CentralMemory present?:", any(paths == parent_path), "\n")
paths[paths == parent_path]


# --- helpers (only if not already defined in your session) ---
library(flowCore)
.bt <- function(x) paste0("`", x, "`")
.get_boolean_filter <- local({
  bf <- NULL
  try(bf <- getFromNamespace("booleanFilter", "flowCore"), silent = TRUE)
  if (is.null(bf)) try(bf <- getFromNamespace("booleanFilter", "flowWorkspace"), silent = TRUE)
  if (is.null(bf)) {
    function(...) { stop("booleanFilter ctor not available") }
  } else bf
})
.mk_bool <- function(expr_str, filter_id) {
  expr <- parse(text = expr_str)[[1]]
  .get_boolean_filter(expr, filterId = filter_id)
}

b <- 1
parent_path <- paste0("/", rootPaths$path[rootPaths$name == "CD8Teff/CentralMemory"])
and_label   <- "CD39- and CRTH2-"

# 1) Ensure CD39- and CRTH2- exist in gateListAll/gatesAll (synthesize NOT of the + gates if needed)
for (neg in c("CD39-","CRTH2-")) {
  if (!any(gateListAll$node == neg)) {
    pos <- if (neg == "CD39-") "CD39+" else "CRTH2+"
    stopifnot(any(gateListAll$node == pos))
    exprs <- paste0("!", .bt(pos))                 # e.g., !`CD39+`
    gate_ <- .mk_bool(exprs, neg)
    # append to all batches
    for (iBatch in seq_along(gatesAll)) {
      gatesAll[[iBatch]][[ length(gatesAll[[iBatch]]) + 1 ]] <- gate_
    }
    gateListAll <- dplyr::bind_rows(
      gateListAll,
      data.frame(node=neg, idx=nrow(gateListAll)+1, dependsOn=I(list(pos)),
                 type="boolean", cellType=NA, RA=NA, flowJoName=NA, parent="root",
                 stringsAsFactors = FALSE)
    )
  }
}

# convenience to add a single gate object under a parent
.add_one <- function(gs_one, label, gate_obj, parent) {
  gate_named <- .fix_gate_names(gs_one, gate_obj)
  add_new_node_workspace(gs_one, label, gate_named, parent = parent)
}

# 2) Add CD39- and CRTH2- under the CentralMemory parent
for (lab in c("CD39-","CRTH2-")) {
  iGate <- which(gateListAll$node == lab)[1]
  idx   <- gateListAll$idx[iGate]
  gate_obj <- gatesAll[[b]][[idx]]
  .add_one(gs[[b]], lab, gate_obj, parent = parent_path)
}

# Make AND: `CD39-` & `CRTH2-` under the same parent
and_expr  <- paste(.bt("CD39-"), .bt("CRTH2-"), sep="&")
and_gate  <- .mk_bool(and_expr, and_label)
.add_one(gs[[b]], and_label, and_gate, parent = parent_path)

# 3) Add CCR4+ under the AND node
iCCR4 <- which(gateListAll$node == "CCR4+")[1]
idxCCR <- gateListAll$idx[iCCR4]
gate_ccr <- gatesAll[[b]][[idxCCR]]
and_path <- paste0(parent_path, "/", and_label)
.add_one(gs[[b]], "CCR4+", gate_ccr, parent = and_path)

# Recompute and pull counts for the three nodes
recompute(gs[[b]])
keep <- c(parent_path, and_path, paste0(and_path, "/CCR4+"))
counts_b1 <- gs_pop_get_count_fast(gs[[b]], format="long") |>
  dplyr::filter(Population %in% keep)

counts_b1

## test the AND gates' stored expression
# Grab the gate for the AND node from batch 1
and_path <- paste0("/", rootPaths$path[rootPaths$name=="CD8Teff/CentralMemory"],
                   "/", "CD39- and CRTH2-")
g_and <- gs_pop_get_gate(gs[[1]], and_path)[[1]]  # first sample’s gate object

class(g_and)                 # should say "booleanFilter" (or similar)
slotNames(g_and)             # list slots
# Try common slots that may hold the expression:
try(g_and@expr, silent = TRUE)
try(g_and@expression, silent = TRUE)
try(str(g_and), silent = TRUE)


# list the sibling nodes under the AND gates parent

parent_path <- paste0("/", rootPaths$path[rootPaths$name=="CD8Teff/CentralMemory"])
siblings <- flowWorkspace::gs_get_pop_paths(gs[[1]], path = "full")
siblings[parent_path == dirname(siblings)]  # if this is awkward, just print all and eyeball
# or more simply:
grep(paste0("^", gsub("([\\+\\-\\[\\]\\(\\)\\:\\,\\/])","\\\\\\1", parent_path), "/"), 
     siblings, value = TRUE)







# --- prereqs ------------------- ran 3rd, it error'd out at # 4
library(flowCore)
library(flowWorkspace)

b <- 1
parent_path <- paste0("/", rootPaths$path[rootPaths$name == "CD8Teff/CentralMemory"])
and_label   <- "CD39- and CRTH2-"
and_path    <- paste0(parent_path, "/", and_label)

# 1) Build the literal expression: expression(`CD39-` & `CRTH2-`)
# and_inner <- as.call(list(as.name("&"), as.name("CD39-"), as.name("CRTH2-")))
# and_expr  <- as.call(list(as.name("expression"), and_inner))

# 1) (CoPilot fix: Build the correct expression directly
and_expr <- expression(`CD39-` & `CRTH2-`)


# 2) Get a booleanFilter constructor (from flowCore or flowWorkspace)
bf <- try(getFromNamespace("booleanFilter", "flowCore"), silent = TRUE)
if (inherits(bf, "try-error") || is.null(bf)) {
  bf <- getFromNamespace("booleanFilter", "flowWorkspace")
}

# 3) Construct a named call: booleanFilter(expression(`CD39-` & `CRTH2-`), filterId = "CD39- and CRTH2-")
cl <- list(bf, and_expr, and_label)
names(cl) <- c("", "", "filterId")
bf_call <- as.call(cl)

# 4) Evaluate -> proper booleanFilter, then set it on the existing AND node
# gateAND_fix   <- eval(bf_call)
# gateAND_named <- .fix_gate_names(gs[[b]], gateAND_fix)
# flowWorkspace::gs_pop_set_gate(gs[[b]], and_path, gateAND_named)

# Copilot fix to #4--------------------------------------------
gateAND_fix <- booleanFilter(and_expr, filterId = and_label)
gateAND_named <- .fix_gate_names(gs[[b]], gateAND_fix)
flowWorkspace::gs_pop_set_gate(gs[[b]], and_path, gateAND_named)

# Optional: confirm the stored expression is correct now
g_and <- gs_pop_get_gate(gs[[b]], and_path)[[1]]
g_and@expr     # should print: expression(`CD39-` & `CRTH2-`)
g_and@deparse  # should deparse to something with `CD39-` & `CRTH2-`

# 5) Recompute and fetch counts for the three nodes
recompute(gs[[b]])

keep <- c(
  parent_path,
  and_path,
  paste0(and_path, "/CCR4+")
)

counts_b1 <- gs_pop_get_count_fast(gs[[b]], format = "long")
counts_b1[counts_b1$Population %in% keep, ]
