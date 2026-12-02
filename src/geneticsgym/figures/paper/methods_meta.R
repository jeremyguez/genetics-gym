# Method metadata of a figure, from data/methods.tsv (written by ggym from the method tables of the steps the
# figure reads): ids, labels, allele-frequency training and publication years, so that a method added to the
# bundle is drawn, labelled and coloured without editing the scripts. Each script keeps its own spelling of the
# labels of the published methods (meta_labels). Also reads the quantile of the top-of-the-ranking metrics
# (data/q.txt, 0.95 by default) for the axis titles.
# Source it once DATA is set.
local({
  f <- file.path(DATA, "methods.tsv")
  if (!file.exists(f)) stop("data/methods.tsv is missing: ggym writes it with the figure's input tables")
  m <- utils::read.delim(f, stringsAsFactors = FALSE, na.strings = c("NA", ""))
  if (!"source" %in% names(m)) m$source <- "builtin"
  if (!"year" %in% names(m)) m$year <- rep(NA_integer_, nrow(m))
  m <- m[is.na(m$source) | m$source == "builtin", ]
  m$population_af <- as.logical(m$population_af)
  m$gene_constraint <- if ("gene_constraint" %in% names(m)) as.logical(m$gene_constraint) else m$population_af
  META <<- m
})
# methods that incorporate genome-wide population constraint (the colour groups of the figures)
POPFREQ_IDS <- META$name[META$gene_constraint %in% TRUE]
META_YEAR <- setNames(META$year, META$name)

# id -> label: the script's spelling for the methods it names, the registry label for the others
meta_labels <- function(spelling = character()) {
  extra <- setdiff(META$name, names(spelling))
  c(spelling, setNames(META$label[match(extra, META$name)], extra))
}
# labels (under a spelling) of the methods that incorporate genome-wide population constraint
popfreq_labels <- function(labels = meta_labels()) unname(labels[intersect(POPFREQ_IDS, names(labels))])
POPFREQ_LABELS <- popfreq_labels()

TOPQ <- if (file.exists(file.path(DATA, "q.txt"))) as.numeric(readLines(file.path(DATA, "q.txt"))[1]) else 0.95
TOP_PCT <- sprintf("%g%%", round((1 - TOPQ) * 100, 2))

# 18 -> "eighteen", for counts written out in labels
num_word <- function(n) {
  words <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve",
             "thirteen", "fourteen", "fifteen", "sixteen", "seventeen", "eighteen", "nineteen", "twenty")
  if (n >= 1 && n <= length(words)) words[n] else as.character(n)
}
