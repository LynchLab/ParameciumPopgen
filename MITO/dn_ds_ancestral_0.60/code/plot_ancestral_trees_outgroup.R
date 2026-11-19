
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(tibble)
  library(dplyr)
  library(readr)
})

# ============================================================
# 1. INPUT
# ============================================================

trees_file <- "all_ancestral_named_trees.txt"

# ============================================================
# 2. OUTPUT FILES
# ============================================================

pdf_out <- "all_ancestral_named_trees_rooted.pdf"

csv_out <- "closest_internal_node_rooted.csv"

outgroup_csv <- "outgroup_used_per_gene.csv"

rooted_trees_out <- "all_ancestral_named_trees_rerooted.txt"

# ============================================================
# 3. PARSE >GENE + NEWICK TREE BLOCKS
# ============================================================

parse_named_trees <- function(path) {

  if (!file.exists(path)) {
    stop("Input tree file not found: ", path)
  }

  lines <- readLines(path, warn = FALSE)

  tree_names <- character()
  tree_strings <- character()

  current_name <- NULL
  buf <- character()

  flush_block <- function() {

    if (!is.null(current_name) && length(buf) > 0) {

      tree_text <- gsub(
        "\\s+",
        " ",
        paste(buf, collapse = " ")
      )

      tree_names <<- c(
        tree_names,
        current_name
      )

      tree_strings <<- c(
        tree_strings,
        tree_text
      )
    }
  }

  for (ln in lines) {

    ln <- trimws(ln)

    if (!nzchar(ln)) next

    if (grepl("^>", ln)) {

      flush_block()

      current_name <- sub(
        "^>\\s*",
        "",
        ln
      )

      buf <- character()

    } else {

      buf <- c(buf, ln)

    }
  }

  flush_block()

  return(list(
    names = tree_names,
    trees = tree_strings
  ))
}

# ============================================================
# 4. EXTRACT SPECIES CODE
# ============================================================

# Examples:
#
# 6_tbur    -> tbur
# 7_burs    -> burs
# 15_mult   -> mult
# 6_foki    -> foki
# 9_caud_A  -> caud_A
# 21_caud_B -> caud_B

get_species_code <- function(tip) {

  sub(
    "^[0-9]+_",
    "",
    tip
  )
}

# ============================================================
# 5. SELECT OUTGROUP
# ============================================================

# PRIORITY:
#
# 1. tbur + burs clade
# 2. tbur individually
# 3. burs individually
#
# 4. mult + foki clade
# 5. mult individually
# 6. foki individually
#
# 7. caud_A + caud_B clade
# 8. caud_A individually
# 9. caud_B individually
# 10. caud individually
#
# A pair must be monophyletic to be used as a clade.
# If not, use the first available individual species.

pick_outgroup <- function(tr) {

  tips <- tr$tip.label

  codes <- vapply(
    tips,
    get_species_code,
    character(1)
  )

  names(codes) <- tips

  # ----------------------------------------------------------
  # Find an individual species
  # ----------------------------------------------------------

  find_tip <- function(code) {

    hits <- names(codes)[codes == code]

    if (length(hits) == 1) {
      return(hits)
    }

    return(character())
  }

  # ----------------------------------------------------------
  # Check whether a pair forms a clade
  # ----------------------------------------------------------

  try_group <- function(group_codes, group_name) {

    group_tips <- unlist(
      lapply(group_codes, find_tip),
      use.names = FALSE
    )

    if (length(group_tips) != length(group_codes)) {
      return(NULL)
    }

    # Check the two tips form a monophyletic group
    if (is.monophyletic(
      tr,
      group_tips,
      rooted = FALSE
    )) {

      return(list(
        tips = group_tips,
        group = group_name,
        type = "clade"
      ))
    }

    return(NULL)
  }

  # ----------------------------------------------------------
  # Try an individual species
  # ----------------------------------------------------------

  try_single <- function(code) {

    tip <- find_tip(code)

    if (length(tip) == 1) {

      return(list(
        tips = tip,
        group = code,
        type = "single"
      ))
    }

    return(NULL)
  }

  # ==========================================================
  # PRIORITY 1: TBUR + BURS
  # ==========================================================

  result <- try_group(
    c("tbur", "burs"),
    "tbur_burs"
  )

  if (!is.null(result)) {
    return(result)
  }

  # Individual fallback
  for (code in c("tbur", "burs")) {

    result <- try_single(code)

    if (!is.null(result)) {
      return(result)
    }
  }

  # ==========================================================
  # PRIORITY 2: MULT + FOKI
  # ==========================================================

  result <- try_group(
    c("mult", "foki"),
    "mult_foki"
  )

  if (!is.null(result)) {
    return(result)
  }

  # Individual fallback
  for (code in c("mult", "foki")) {

    result <- try_single(code)

    if (!is.null(result)) {
      return(result)
    }
  }

  # ==========================================================
  # PRIORITY 3: CAUD_A + CAUD_B
  # ==========================================================

  result <- try_group(
    c("caud_A", "caud_B"),
    "caud_A_caud_B"
  )

  if (!is.null(result)) {
    return(result)
  }

  # Individual fallback
  for (code in c("caud_A", "caud_B", "caud")) {

    result <- try_single(code)

    if (!is.null(result)) {
      return(result)
    }
  }

  # ==========================================================
  # NO SUITABLE OUTGROUP
  # ==========================================================

  return(list(
    tips = character(),
    group = NA_character_,
    type = "none"
  ))
}

# ============================================================
# 6. READ ANCESTRAL NAMED TREES
# ============================================================

parsed <- parse_named_trees(trees_file)

tree_names <- parsed$names
tree_strings <- parsed$trees

if (length(tree_names) != length(tree_strings)) {

  stop(
    "Parsed names and tree strings have unequal lengths."
  )
}

if (anyDuplicated(tree_names)) {

  stop("Duplicate gene names found.")
}

cat(
  "Total ancestral trees:",
  length(tree_names),
  "\n"
)

# ============================================================
# 7. ROOT TREES BY OUTGROUP PRIORITY
# ============================================================

named_trees <- vector(
  "list",
  length(tree_names)
)

names(named_trees) <- tree_names

outgroup_info <- vector(
  "list",
  length(tree_names)
)

names(outgroup_info) <- tree_names

for (i in seq_along(tree_names)) {

  gene <- tree_names[i]

  tree_text <- tree_strings[i]

  cat("\n")
  cat("============================================\n")
  cat("Processing gene:", gene, "\n")
  cat("============================================\n")

  tr <- read.tree(
    text = tree_text
  )

  # ----------------------------------------------------------
  # Select outgroup
  # ----------------------------------------------------------

  og <- pick_outgroup(tr)

  # ----------------------------------------------------------
  # Root tree
  # ----------------------------------------------------------

  if (length(og$tips) > 0) {

    tr <- root(
      tr,
      outgroup = og$tips,
      resolve.root = TRUE
    )

    cat(
      "Selected outgroup:",
      paste(og$tips, collapse = ", "),
      "\n"
    )

    cat(
      "Outgroup type:",
      og$type,
      "\n"
    )

    cat(
      "Outgroup group:",
      og$group,
      "\n"
    )

  } else {

    warning(
      "No suitable outgroup found for ",
      gene,
      ". Keeping original tree root."
    )
  }

  named_trees[[gene]] <- tr

  outgroup_info[[gene]] <- og
}

# ============================================================
# 8. SAVE OUTGROUP SELECTION SUMMARY
# ============================================================

outgroup_results <- tibble(
  gene = names(named_trees),

  outgroup_group = vapply(
    outgroup_info,
    function(x) x$group,
    character(1)
  ),

  outgroup_type = vapply(
    outgroup_info,
    function(x) x$type,
    character(1)
  ),

  outgroup_tips = vapply(
    outgroup_info,
    function(x) {
      paste(x$tips, collapse = ",")
    },
    character(1)
  )
)

write_csv(
  outgroup_results,
  outgroup_csv
)

cat(
  "\nOutgroup summary saved:",
  outgroup_csv,
  "\n"
)

# ============================================================
# 9. SAVE ROOTED TREES
# ============================================================

con <- file(
  rooted_trees_out,
  open = "w"
)

for (gene in names(named_trees)) {

  tr <- named_trees[[gene]]

  writeLines(
    paste0(">", gene),
    con
  )

  writeLines(
    write.tree(tr),
    con
  )
}

close(con)

cat(
  "Rooted Newick trees saved:",
  rooted_trees_out,
  "\n"
)

# ============================================================
# 10. PLOT ALL ROOTED TREES
# ============================================================

pdf(
  pdf_out,
  width = 12,
  height = 10
)

par(
  mfrow = c(3, 3),
  mar = c(2, 1, 3, 1)
)

for (gene in names(named_trees)) {

  tr <- named_trees[[gene]]

  og <- outgroup_info[[gene]]

  # ----------------------------------------------------------
  # Plot title
  # ----------------------------------------------------------

  outgroup_label <- if (
    length(og$tips) > 0
  ) {

    paste(
      og$tips,
      collapse = ", "
    )

  } else {

    "none"
  }

  plot(
    tr,
    main = paste0(
      gene,
      " | outgroup: ",
      outgroup_label
    ),
    show.node.label = FALSE,
    cex = 0.7
  )

  # ----------------------------------------------------------
  # Plot ancestral internal node labels
  # ----------------------------------------------------------

  nTips <- length(tr$tip.label)

  Nnode <- tr$Nnode

  if (
    !is.null(tr$node.label) &&
    Nnode > 0
  ) {

    node_ids <- (nTips + 1):(nTips + Nnode)

    labs <- tr$node.label

    if (length(labs) < Nnode) {

      labs <- c(
        labs,
        rep(
          "",
          Nnode - length(labs)
        )
      )

    } else if (length(labs) > Nnode) {

      labs <- labs[1:Nnode]
    }

    labs[is.na(labs)] <- ""

    valid <- which(
      nzchar(labs)
    )

    if (length(valid) > 0) {

      nodelabels(
        text = labs[valid],
        node = node_ids[valid],
        frame = "circle",
        bg = "lightblue",
        cex = 0.6
      )
    }
  }
}

dev.off()

cat(
  "\nPDF saved:",
  pdf_out,
  "\n"
)

# ============================================================
# 11. CLOSEST INTERNAL NODE PER SPECIES
# ============================================================

# Default:
#   Return the label of the immediate parent internal node.
#
# Special rule:
#   If a selected outgroup tip connects directly to the root,
#   return the labelled internal node on the opposite side
#   of the root, when one exists.

get_tip_internal_node <- function(
    tree,
    gene_name,
    outgroup
) {

  edge <- tree$edge

  n_tips <- length(
    tree$tip.label
  )

  # ----------------------------------------------------------
  # Immediate parent node for each terminal species
  # ----------------------------------------------------------

  parents <- edge[
    match(
      1:n_tips,
      edge[, 2]
    ),
    1
  ]

  # ----------------------------------------------------------
  # Identify root
  # ----------------------------------------------------------

  root_candidates <- setdiff(
    unique(edge[, 1]),
    edge[, 2]
  )

  root_id <- if (
    length(root_candidates) > 0
  ) {

    root_candidates[1]

  } else {

    NA_integer_
  }

  # ----------------------------------------------------------
  # Extract parent internal node labels
  # ----------------------------------------------------------

  internal_labels <- rep(
    "",
    n_tips
  )

  if (!is.null(tree$node.label)) {

    idx <- parents - n_tips

    ok <- which(
      idx >= 1 &
      idx <= length(tree$node.label)
    )

    internal_labels[ok] <- tree$node.label[idx[ok]]
  }

  internal_labels[is.na(internal_labels)] <- ""

  # ----------------------------------------------------------
  # Special rule for selected outgroup tips at root
  # ----------------------------------------------------------

  if (
    length(outgroup$tips) > 0 &&
    !is.na(root_id)
  ) {

    for (outgroup_tip in outgroup$tips) {

      og_i <- match(
        outgroup_tip,
        tree$tip.label
      )

      if (is.na(og_i)) next

      # Only apply when tip is directly connected to root
      if (parents[og_i] != root_id) next

      children_of_root <- edge[
        edge[, 1] == root_id,
        2
      ]

      other_children <- setdiff(
        children_of_root,
        og_i
      )

      if (length(other_children) == 0) next

      other_child <- other_children[1]

      if (
        other_child <= n_tips ||
        is.null(tree$node.label)
      ) {
        next
      }

      idx2 <- other_child - n_tips

      if (
        idx2 >= 1 &&
        idx2 <= length(tree$node.label)
      ) {

        internal_labels[og_i] <-
          tree$node.label[idx2]
      }
    }
  }

  internal_labels[is.na(internal_labels)] <- ""

  # ----------------------------------------------------------
  # Extract species codes
  # ----------------------------------------------------------

  species_code <- vapply(
    tree$tip.label,
    get_species_code,
    character(1)
  )

  # ----------------------------------------------------------
  # Flag selected outgroup tips
  # ----------------------------------------------------------

  is_outgroup <- tree$tip.label %in% outgroup$tips

  # ----------------------------------------------------------
  # Return results
  # ----------------------------------------------------------

  tibble(
    gene = gene_name,

    species_tip = tree$tip.label,

    species_code = species_code,

    outgroup_group = outgroup$group,

    outgroup_type = outgroup$type,

    outgroup_used = paste(
      outgroup$tips,
      collapse = ","
    ),

    is_outgroup = is_outgroup,

    closest_internal_node = internal_labels
  )
}

# ============================================================
# 12. GENERATE CLOSEST INTERNAL NODE CSV
# ============================================================

all_results <- tibble()

for (gene in names(named_trees)) {

  tr <- named_trees[[gene]]

  og <- outgroup_info[[gene]]

  result <- get_tip_internal_node(
    tree = tr,
    gene_name = gene,
    outgroup = og
  )

  all_results <- bind_rows(
    all_results,
    result
  )
}

all_results <- all_results %>%
  arrange(
    gene,
    species_code
  )

write_csv(
  all_results,
  csv_out
)

cat(
  "\nClosest internal nodes saved:",
  csv_out,
  "\n"
)

# ============================================================
# 13. FINAL SUMMARY
# ============================================================

cat("\n")
cat("============================================\n")
cat("ANALYSIS COMPLETED\n")
cat("============================================\n")

cat(
  "Total gene trees:",
  length(named_trees),
  "\n"
)

cat(
  "PDF:",
  pdf_out,
  "\n"
)

cat(
  "Closest node CSV:",
  csv_out,
  "\n"
)

cat(
  "Outgroup summary:",
  outgroup_csv,
  "\n"
)

cat(
  "Rooted trees:",
  rooted_trees_out,
  "\n"
)

cat("============================================\n")

