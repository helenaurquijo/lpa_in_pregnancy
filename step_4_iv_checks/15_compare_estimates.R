################################################################################
#                Compare mixed-sex with female-only Lp(a) SNPs                 #
################################################################################

print(Sys.time())

## Initialise renv
source("renv/activate.R")

## Load packages
library(TwoSampleMR)
library(tidyverse)
library(data.table)
library(ggplot2)
library(biomaRt)

## Load env and paths
readRenviron("config.env")
projectdir <- Sys.getenv("projectdir")

################################################################################
# Get female-only Lp(a) estimates - only run once

# ## Data from Nealelab UK Biobank GWAS (https://www.nealelab.is/uk-biobank)

# setwd(paste0(projectdir, "/data/iv_checks"))

# system("wget https://broad-ukb-sumstats-us-east-1.s3.amazonaws.com/round2/additive-tsvs/30790_raw.gwas.imputed_v3.female.varorder.tsv.bgz -O 30790_raw.gwas.imputed_v3.female.varorder.tsv.bgz")

################################################################################
# Load mixed-sex IV estimates

setwd(paste0(projectdir, "/results/iv_checks"))

## Load mixed-sex Lp(a) estimates
mixed_lpa <- fread(paste0(projectdir, "/data/exposures/instruments/exp_dat_main_lpa.txt")) %>%
  as.data.frame() %>%
  mutate(
    minor_allele = if_else(eaf < 0.5, effect_allele, other_allele),
    major_allele = if_else(eaf < 0.5, other_allele, effect_allele)
  ) %>%
  mutate(Phenotype = "Lp(a)_mixed")

## Limit SNPs to those present in MR-PREG
out_file <- paste0(projectdir, "/data/outcomes/ma_out_dat.txt")

mixed_lpa <- mixed_lpa %>%
  filter(SNP %in% fread(out_file)$SNP)

## Exclude SNPs absent from the LD reference panel (dropped at harmonisation of summary data with 1kg3 for gIVW)
refpan_snps <- fread(paste0(Sys.getenv("refpan"), ".bim"), header = FALSE, select = 2)$V2

mixed_lpa %>% filter(!SNP %in% refpan_snps) %>% dplyr::select(SNP)  # SNPs being excluded

mixed_lpa <- mixed_lpa %>%
  filter(SNP %in% refpan_snps)

nrow(mixed_lpa)

## Extract rsid coordinates for GRCh37
snp_mart_GRCh37 <- useEnsembl(
  biomart = "snp",
  dataset = "hsapiens_snp",
  GRCh    = 37)

## Perform query
info <- getBM(
  attributes = c("refsnp_id", "chr_name", "chrom_start", "chrom_end", "allele"),
  filters    = "snp_filter",
  values     = unique(mixed_lpa$SNP),
  mart       = snp_mart_GRCh37
)

## detect cases where alleles do not correspond between sources
mixed_lpa %>%
  left_join(info, by = c("SNP" = "refsnp_id")) %>%
  # minor and major allele both need to appear in the allele column from biomaRt
  filter(!str_detect(allele, minor_allele) | !str_detect(allele, major_allele))

# <0 rows> (or 0-length row.names)

## Add GRCh37 chr:pos id
mixed_lpa <- mixed_lpa %>%
  left_join(info, by = c("SNP" = "refsnp_id")) %>%
  mutate(chr_pos = paste(chr_name, chrom_start, sep = ":"))


################################################################################
# Load female-only IV estimates

## Load and add rsids to variants
#  Neale variant id is chr:pos:ref:alt; beta refers to the alt allele
#  Read only the needed columns, split the id with data.table and filter to the
#  mixed-sex positions before converting to a data.frame
female_lpa <- fread(
  paste0(projectdir, "/data/iv_checks/30790_raw.gwas.imputed_v3.female.varorder.tsv.bgz"),
  select = c("variant", "minor_allele", "minor_AF", "n_complete_samples", "beta", "se", "pval")
)
female_lpa[, c("chr", "position", "other_allele", "effect_allele") := tstrsplit(variant, ":", fixed = TRUE)]
female_lpa[, chr_pos := paste(chr, position, sep = ":")]
female_lpa <- as.data.frame(female_lpa[chr_pos %in% mixed_lpa$chr_pos])

## Match to mixed-sex SNPs on chr:pos only; harmonise_data() aligns the alleles
female_lpa <- mixed_lpa %>%
  dplyr::select(SNP, chr_pos) %>%
  left_join(female_lpa, by = "chr_pos") %>%
  mutate(
    # minor_AF is not always the alt (effect) allele frequency
    eaf = if_else(minor_allele == effect_allele, minor_AF, 1 - minor_AF),
    Phenotype = "Lp(a)_female"
  )

## Checks: SNPs with no match, and SNPs matching more than one record (multi-allelic sites)
female_lpa %>% filter(is.na(variant)) %>% dplyr::select(SNP, chr_pos)
female_lpa %>% filter(duplicated(SNP) | duplicated(SNP, fromLast = TRUE)) %>%
  dplyr::select(SNP, variant)


################################################################################
# Harmonise estimates

female <- format_data(female_lpa, type = "exposure")
mixed <- format_data(mixed_lpa, type = "outcome")

dat <- harmonise_data(female, mixed, action = 2)

################################################################################
# Compare estimates

## Scatter plot of female-only vs mixed-sex estimates
# save plot

## Keep SNPs that survived harmonisation
dat_plot <- dat %>% filter(mr_keep)

## Add variance explained (r2) from the mixed-sex file (dropped by format_data())
dat_plot <- dat_plot %>%
  left_join(mixed_lpa %>% dplyr::select(SNP, r2), by = "SNP")

## Pearson correlation between mixed-sex and female-only effects
cor_res <- cor.test(dat_plot$beta.outcome, dat_plot$beta.exposure, method = "pearson")

## Linear regression of female-only on mixed-sex effects
lm_res <- lm(beta.exposure ~ beta.outcome, data = dat_plot)
lm_coef <- summary(lm_res)$coefficients
lm_ci <- confint(lm_res)

cor_label <- sprintf(
  paste0(
    "Pearson r = %.2f (95%% CI %.2f to %.2f), p = %s\n",
    "Slope = %.2f (95%% CI %.2f to %.2f)\n",
    "Intercept = %.2f (95%% CI %.2f to %.2f)\n",
    "n SNPs = %d"
  ),
  cor_res$estimate, cor_res$conf.int[1], cor_res$conf.int[2],
  format.pval(cor_res$p.value, digits = 2, eps = 1e-300),
  lm_coef["beta.outcome", "Estimate"], lm_ci["beta.outcome", 1], lm_ci["beta.outcome", 2],
  lm_coef["(Intercept)", "Estimate"], lm_ci["(Intercept)", 1], lm_ci["(Intercept)", 2],
  nrow(dat_plot)
)

p_compare <- ggplot(dat_plot, aes(x = beta.outcome, y = beta.exposure)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_vline(xintercept = 0, colour = "grey80") +
  # line of equality: points on it have identical effects in both samples
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey50") +
  # fitted linear regression (female-only ~ mixed-sex) with 95% CI band
  geom_smooth(method = "lm", formula = y ~ x, colour = "#B2182B", fill = "#B2182B",
              alpha = 0.15, linewidth = 0.8) +
  # point size proportional to variance in Lp(a) explained by the SNP (mixed-sex)
  geom_point(aes(size = r2), colour = "#2166AC", alpha = 0.45) +
  scale_size_area(name = expression(R^2 ~ "(mixed-sex)"), max_size = 8) +
  # 95% CIs drawn on top of the points so they are not hidden:
  # vertical = female-only (se.exposure), horizontal = mixed-sex (se.outcome)
  geom_errorbar(
    aes(ymin = beta.exposure - 1.96 * se.exposure,
        ymax = beta.exposure + 1.96 * se.exposure),
    width = 0, colour = "grey15", linewidth = 0.25
  ) +
  geom_errorbarh(
    aes(xmin = beta.outcome - 1.96 * se.outcome,
        xmax = beta.outcome + 1.96 * se.outcome),
    height = 0, colour = "grey15", linewidth = 0.25
  ) +
  annotate(
    "label", x = -Inf, y = Inf, label = cor_label,
    hjust = 0, vjust = 1, size = 3.5,label.padding = unit(0.5, "lines"),
    fill = alpha("white", 0.8)
  ) +
  labs(
    x = "Mixed-sex Lp(a) SNP effect (beta, 95% CI)",
    y = "Female-only Lp(a) SNP effect (beta, 95% CI)",
    subtitle = "Dashed line: y = x; red line: linear regression fit (95% CI)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

ggsave(
  filename = paste0(projectdir, "/results/iv_checks/iv_sex_comparison.png"),
  plot = p_compare,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)

## Save correlation result
data.frame(
  r = unname(cor_res$estimate),
  lower_ci = cor_res$conf.int[1],
  upper_ci = cor_res$conf.int[2],
  p = cor_res$p.value,
  slope = lm_coef["beta.outcome", "Estimate"],
  slope_lower_ci = lm_ci["beta.outcome", 1],
  slope_upper_ci = lm_ci["beta.outcome", 2],
  slope_p = lm_coef["beta.outcome", "Pr(>|t|)"],
  intercept = lm_coef["(Intercept)", "Estimate"],
  intercept_lower_ci = lm_ci["(Intercept)", 1],
  intercept_upper_ci = lm_ci["(Intercept)", 2],
  n_snps = nrow(dat_plot)
) %>%
  fwrite(paste0(projectdir, "/results/iv_checks/iv_sex_correlation.txt"), sep = "\t")
