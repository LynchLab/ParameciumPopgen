
setwd('/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/revision/dnds_results_rev/select_foreground')

fin <- 'select_foreground_lnL_by_gene.csv'
fout <- 'select_foreground_lrt_results.csv'

## significance threshold
alpha <- 0.05

## read lnL table
df <- read.csv(
  file = fin,
  na.strings = c("", "NA")
)

## convert lnL columns to numeric
df$ModelA_lnL <- as.numeric(df$ModelA_lnL)
df$null_lnL <- as.numeric(df$null_lnL)

## keep only rows with both lnL values
df <- df[
  is.finite(df$ModelA_lnL) &
  is.finite(df$null_lnL),
]

## likelihood-ratio test
## LRT = 2 * (lnL_alt - lnL_null)
df$LRT <- 2 * (df$ModelA_lnL - df$null_lnL)

## negative LRT values set to zero
df$LRT[df$LRT < 0] <- 0

## standard branch-site Model A mixture test
## 50% point mass at zero + 50% chi-square(1)
df$p <- ifelse(
  df$LRT <= 0,
  1,
  0.5 * pchisq(
    q = df$LRT,
    df = 1,
    lower.tail = FALSE
  )
)

## Holm correction across all tests
df$adjp <- p.adjust(
  p = df$p,
  method = "holm"
)

## significant after correction
df$sig <- df$adjp < alpha

## sort by raw p-value
df <- df[order(df$p), ]

## remove source-file columns from final output
df <- df[, !(
  names(df) %in%
    c("ModelA_source", "null_source")
)]

## write final results
write.csv(
  x = df,
  file = fout,
  quote = FALSE,
  row.names = FALSE
)

## summary
cat("Total tests:", nrow(df), "\n")
cat("Significant (raw p < 0.05):",
    sum(df$p < alpha), "\n")
cat("Significant (Holm-adjusted p < 0.05):",
    sum(df$sig), "\n")
cat("Saved:", fout, "\n")

