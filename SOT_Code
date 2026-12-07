# Solid Organ Transplant Metagenomic Testing
# Natasha Spottiswoode
# October 2026 (revised for reviewer response); December 2026 (code cleanup)
#
# Input:  Input/SOT_publication_data.csv (organism names are reproduced as
#         entered at chart review; canonicalise() below standardises them)
# Output: Outputs/ (created if missing)

# =============================================================================
# FIGURE / TABLE MAP (manuscript numbering after revision)
# =============================================================================
#   Table 1        Organism impact assessment scale — NOT generated here
#   Table 2        Clinical + demographic characteristics by positive impact (n=141)
#   Figure 1       Diagnosis lollipop plot                        (all 145)
#   Figure 2       Clinical utility by organism, 3 panels (A/B/C) (n=141)
#   Figure 3       Versa score violin plots, 2 panels (A/B)
#   Figure 4       Mortality by pathogen count                    (all 145)
#
#   Supp Figure 1  Flow diagram of cohort — built in PowerPoint
#   Supp Figure 2  Spiral diagram                                 (all 145)
#   Supp Figure 3  Flow diagram of organism/test impact — built in PowerPoint
#   Supp Figure 4  Alluvial / Sankey, a = POPS, b = non-POPS      (n=141)
#   Supp Figure 5  Figure 2 restricted to positive vs neutral     (n=141)
#   Supp Figure 6  Violin plot, utility prompt -> utility outcome
#   Supp Figure 7  Mortality by organism / category, 3 panels     (all 145)
#
#   Supp Table 1   CMT by test indication — generated separately
#                  (cmt_by_syndrome.R; CMT variables are not in the public CSV)
#   Supp Table 2   Diagnostic performance per category            (all 145)
#   Supp Table 3   Diagnostic performance per pathogen            (all 145)
#   Supp Table 4   Details of each POPS diagnosis  (CMT columns filled manually)
#   Supp Table 5   Timing of CMT vs mNGS           (filled manually)
#   Supp Table 6   Details of positive impacts     (Details filled manually)
#   Supp Table 7   Details of negative impacts     (Details filled manually)
#
#   Text-only outputs: mNGS-first/only diagnoses, impact summary, polymicrobial
#   tests, threshold breakdown by impact, ICU-adjusted mortality, note-content
#   subanalysis.
#
#   Not reproducible from the public CSV: Table 2 age medians (ages are
#   released only as 10-year bands), inter-reviewer Cohen's kappa (initial
#   pre-consensus ratings not released), and Supp Table 1 (see above).
# =============================================================================

library(ggpattern)
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(stringr)
library(svglite)
library(broom)
library(pROC)
library(ggalluvial)

# =============================================================================
# DATA LOAD
# =============================================================================
dir.create("Outputs", showWarnings = FALSE)

sot     <- read.csv("Input/SOT_publication_data.csv", check.names = FALSE)
sot_dot <- read.csv("Input/SOT_publication_data.csv", check.names = TRUE)

sot[["Any Antibiotics"]] <- ifelse(is.na(sot[["Any Antibiotics"]]), "No",
                                   sot[["Any Antibiotics"]])
sot[["Inpatient"]] <- ifelse(is.na(sot[["Length of Stay"]]), "Outpatient", "Inpatient")

all_pids <- unique(sot[["Patient ID"]])

# SOT9, SOT85, SOT86, SOT145: impact could not be assessed. Excluded from
# clinical impact outputs only (Table 2, Figure 2, Supp Figures 4-5, Supp
# Tables 6-7, and the utility-outcome violin panels). 1 additional patient is
# missing EMR data for AI analyses and is excluded from Figure 3 and Supp
# Figure 6. All other outputs retain all 145 patients.
uninterpretable_ids <- c("SOT9", "SOT85", "SOT86", "SOT145")
sot_141 <- sot %>% filter(!`Patient ID` %in% uninterpretable_ids)
cat("Patients after exclusion:", nrow(sot_141), "\n")

# =============================================================================
# CANONICAL ORGANISM HANDLING
# This section helps to simplify and clean organism names
#   canonicalise() : raw string -> preferred spelling
#   get_genus()    : raw string -> analysis key (e.g. "Mycobacteria (Non-TB)")
#   get_category() : genus -> POPS/Other x kingdom (Supp Tables 2-3, Fig 2C)
#   get_type()     : genus -> coarse type (Fig 1, Fig 2B, Supp Fig 7)
#   is_pops()      : genus -> TRUE/FALSE
#   display_name() : genus -> label for tables and figure axes
# =============================================================================
organism_synonyms <- c(
  "rhizopus delemar"                           = "Mucorales",
  "rhizopus microsporus"                       = "Mucorales",
  "rhizopus spp."                              = "Mucorales",
  "saksenaea vasiformis"                       = "Mucorales",
  "cytomegalovirus"                            = "CMV",
  "cytomegalovirus (cmv)"                      = "CMV",
  "epstein-barr virus"                         = "EBV",
  "epstein barr virus"                         = "EBV",
  "epstein-barr virus (ebv)"                   = "EBV",
  "hsv1"                                       = "HSV-1",
  "hsv2"                                       = "HSV-2",
  "herpes simplex virus 1"                     = "HSV-1",
  "herpes simplex virus type 1 (hsv-1)"        = "HSV-1",
  "hhv6"                                       = "HHV-6",
  "kaposi sarcoma associated herpesvirus"      = "HHV-8",
  "vzv"                                        = "VZV",
  "varicella-zoster virus (vzv)"               = "VZV",
  "bk polyomavirus"                            = "Human polyomavirus",
  "bk polyomavirus (betapolyomavirus hominis)" = "Human polyomavirus",
  "jc polyomavirus"                            = "Human polyomavirus",
  "human polyomavirus 6"                       = "Human polyomavirus",
  "human polyomavirus 7"                       = "Human polyomavirus",
  "human polyomavirus spp."                    = "Human polyomavirus",
  "torque teno virus 28"                       = "Torque teno virus",
  "human parvovirus b19"                       = "Parvovirus B19",
  "human adenovirus b"                         = "Adenovirus",
  "mycobacterium tuberculosis"                 = "M. tuberculosis",
  "pulmonary tb"                               = "M. tuberculosis",
  "tb"                                         = "M. tuberculosis",
  "mycobacterium chimera"                      = "Mycobacterium chimaera",
  "lomentospora prolificans"                   = "Lomentospora/Scedosporium",
  "scedosporium apiospermium"                  = "Scedosporium apiospermum",
  "e coli"                                     = "Escherichia coli",
  "e. coli"                                    = "Escherichia coli",
  "eschericia coli"                            = "Escherichia coli",
  "bartonella henslae"                         = "Bartonella henselae",
  "acinetobacter baumanii"                     = "Acinetobacter baumannii",
  "actinetobacter baumanii"                    = "Acinetobacter baumannii",
  "rothia (stomatococcus) mucilaginosa"        = "Rothia mucilaginosa",
  "rothia mucilaginoa"                         = "Rothia mucilaginosa",
  "mycoplasma hominid"                         = "Mycoplasma hominis",
  "bacillus cerius"                            = "Bacillus cereus",
  "weissella confus"                           = "Weissella confusa"
)

canonicalise <- function(name) {
  s   <- trimws(gsub("\\s+", " ", as.character(name)))
  key <- tolower(s)
  if (key %in% names(organism_synonyms)) return(unname(organism_synonyms[[key]]))
  s
}

cap_first <- function(s) {
  if (is.na(s) || nchar(s) == 0) return(s)
  paste0(toupper(substring(s, 1, 1)), substring(s, 2))
}

get_genus <- function(name) {
  nm <- canonicalise(name)
  g  <- function(p) grepl(p, nm, ignore.case = TRUE)
  
  # Agents of mucormycosis (Appendix 1) roll up to a single "Mucorales" group.
  if (g(paste0("^saksenaea|^mucor|^rhizopus|^rhizomucor|^lichtheimia|^absidia|",
               "^cunninghamella|^apophysomyces|^syncephalastrum|^actinomucor|",
               "^cokeromyces")))         return("Mucorales")
  if (g("lomentospora|scedosporium"))       return("Lomentospora/Scedosporium")
  if (g("^CMV$|^cytomegalovirus"))          return("CMV")
  if (g("epstein|^EBV$"))                   return("EBV")
  if (g("HSV.?1"))                          return("HSV-1")
  if (g("HSV.?2"))                          return("HSV-2")
  if (g("^HHV"))                            return(toupper(nm))
  if (g("varicella|^VZV$"))                 return("VZV")
  if (g("polyomavirus"))                    return("Human polyomavirus")
  if (g("torque teno"))                     return("Torque teno virus")
  if (g("parvovirus"))                      return("Parvovirus")
  if (g("adenovirus"))                      return("Adenovirus")
  if (g("parainfluenza"))                   return("Parainfluenza")
  if (g("rhinovirus"))                      return("Rhinovirus")
  if (g("sars.cov|covid"))                  return("SARS-CoV-2")
  if (g("^RSV$|respiratory syncytial"))     return("RSV")
  if (g("^coccidi"))                        return("Coccidioides")
  
  # Mycobacteria roll up to TB vs non-TB rather than splitting to species.
  # Mycobacteroides (e.g. M. abscessus, recently reclassified) counts as non-TB.
  if (g("^Mycobacterium|^Mycobacteroides|^M\\.")) {
    if (g("tuberculos")) return("M. tuberculosis")
    return("Mycobacteria (Non-TB)")
  }
  
  if (g("^Staphylococcus aureus"))          return("Staphylococcus aureus")
  if (g("^Streptococcus pneumoniae"))       return("Streptococcus pneumoniae")
  if (g("^Streptococcus pyogenes"))         return("Streptococcus pyogenes")
  if (g("^Pseudomonas aeruginosa"))         return("Pseudomonas aeruginosa")
  
  cap_first(strsplit(nm, " ")[[1]][1])
}

# POPS genera follow Methods and Supplementary Appendix 1. Mucorales and
# dematiaceous molds are open-ended groups ("and others" in Appendix 1); the
# lists below cover the common genera and can be extended.
pops_parasite_genera <- c("Balamuthia", "Acanthamoeba", "Naegleria", "Toxoplasma",
                          "Leishmania", "Trypanosoma", "Cryptosporidium", "Plasmodium",
                          "Babesia", "Strongyloides", "Schistosoma", "Entamoeba",
                          "Encephalitozoon", "Enterocytozoon", "Microsporidia")
pops_fungal_genera <- c("Aspergillus", "Blastomyces", "Coccidioides", "Cryptococcus",
                        "Fusarium", "Histoplasma", "Lomentospora", "Neoconidiobolus",
                        "Pneumocystis", "Scedosporium", "Sporothrix", "Trichosporon",
                        "Mucorales")
dematiaceous_mold_genera <- c("Alternaria", "Bipolaris", "Cladophialophora", "Cladosporium",
                              "Curvularia", "Exophiala", "Exserohilum", "Fonsecaea",
                              "Ochroconis", "Phaeoacremonium", "Phialophora",
                              "Rhinocladiella", "Verruconis")
pops_bacterial_genera <- c("Chlamydia", "Coxiella", "Bartonella", "Bordetella", "Borrelia",
                           "Brucella", "Burkholderia", "Francisella", "Legionella",
                           "Leptospira", "Listeria", "Mycoplasma", "Nocardia",
                           "Ureaplasma", "Shigella")
# Mycobacterium and Mycobacteroides are handled by get_genus() and the
# "POPS Mycobacteria" rule below.

# Whole-genus match at the start of the string (so "Nocardia" does not also
# match e.g. "Nocardiopsis").
genus_regex <- function(genera) paste0("^(", paste(genera, collapse = "|"), ")([^A-Za-z]|$)")

get_category <- function(gn) {
  g <- function(p) grepl(p, gn, ignore.case = TRUE)
  
  if (g("^Mycobacteri|^M\\. tuberculosis")) return("POPS Mycobacteria")
  if (g(genus_regex(pops_parasite_genera))) return("POPS Parasites")
  if (g(genus_regex(c(pops_fungal_genera, dematiaceous_mold_genera))))
    return("POPS Fungi")
  if (g("^Adenovirus|^Parvovirus")) return("POPS DNA virus")
  if (g(genus_regex(pops_bacterial_genera))) return("POPS Bacteria")
  if (g("^Rhinovirus|^Parainfluenza|^SARS-CoV-2|^RSV")) return("ssRNA virus")
  if (g("^CMV$|^EBV$|^HSV|^HHV|^Torque teno|^Human polyomavirus|^VZV$"))
    return("Other DNA virus")
  if (g("^Candida|^Malassezia")) return("Other Fungi")
  "Other Bacteria"
}

get_type <- function(gn) {
  cc <- get_category(gn)
  if (cc %in% c("POPS Fungi", "Other Fungi"))                        return("Fungi")
  if (cc %in% c("POPS Bacteria", "Other Bacteria"))                  return("Bacteria")
  if (cc == "POPS Mycobacteria")                                     return("Mycobacteria")
  if (cc %in% c("POPS DNA virus", "Other DNA virus", "ssRNA virus")) return("Viruses")
  if (cc == "POPS Parasites")                                        return("Parasites")
  "Other"
}

is_pops <- function(gn) grepl("^POPS ", get_category(gn))

display_overrides <- c(
  "Mucorales"    = "Mucormycosis",
  "Balamuthia"   = "Balamuthia mandrillaris",
  "Pneumocystis" = "Pneumocystis jirovecii"
)

display_name <- function(gn) {
  if (gn %in% names(display_overrides)) return(unname(display_overrides[[gn]]))
  if (grepl("[ /.]", gn)) return(gn)
  if (get_category(gn) %in% c("POPS DNA virus", "Other DNA virus", "ssRNA virus")) return(gn)
  paste0(gn, " spp.")
}

as_genus    <- function(x) vapply(x, get_genus,     character(1), USE.NAMES = FALSE)
as_category <- function(x) vapply(x, get_category,  character(1), USE.NAMES = FALSE)
as_type     <- function(x) vapply(x, get_type,      character(1), USE.NAMES = FALSE)
as_pops     <- function(x) vapply(x, is_pops,       logical(1),   USE.NAMES = FALSE)
as_label    <- function(x) vapply(x, display_name,  character(1), USE.NAMES = FALSE)

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================
fmt_pval <- function(p) {
  if (is.na(p)) return("-")
  if (p < 0.001) return("<0.001")
  formatC(round(p, 3), format = "f", digits = 3)
}

fmt_median_iqr <- function(x) {
  x <- as.numeric(x[!is.na(x)])
  if (length(x) == 0) return("NA")
  sprintf("%.1f (%.1f \u2013 %.1f)", median(x), quantile(x, 0.25), quantile(x, 0.75))
}

fmt_n_pct <- function(x, n_total) {
  n <- sum(x == 1 | x == TRUE, na.rm = TRUE)
  sprintf("%d (%.1f%%)", n, 100 * n / n_total)
}

pval_continuous <- function(x, grp) tryCatch(wilcox.test(x ~ grp)$p.value,
                                             error = function(e) NA)

pval_categorical <- function(x, grp) {
  tbl <- table(x, grp)
  tryCatch(fisher.test(tbl)$p.value, error = function(e) NA_real_)
}

has_pattern <- function(col, pattern, all_patterns = NULL) {
  x <- as.character(col)
  x[is.na(x)] <- ""
  
  if (!is.null(all_patterns)) {
    supersets <- all_patterns[all_patterns != pattern &
                                grepl(pattern, all_patterns, fixed = TRUE)]
    for (s in supersets) x <- gsub(s, "", x, fixed = TRUE)
  }
  
  as.integer(grepl(pattern, x, fixed = TRUE))
}

positive_impact_strings <- c(
  "Positive Impact: Change in therapy by mNGS results",
  "Positive Impact: Procedure done as a result of testing",
  "Positive Impact: Procedure avoided as a result of testing",
  "Positive Impact: mNGS resulted in hospital infection prevention intervention"
)

is_positive_impact <- function(impact_string) {
  if (is.na(impact_string) || trimws(impact_string) == "") return(FALSE)
  any(sapply(positive_impact_strings, function(p) grepl(p, impact_string, fixed = TRUE)))
}

# =============================================================================
# SHARED PLOT SETUP
# =============================================================================
category_colors <- c(
  "Bacteria"     = "#08519c",
  "Mycobacteria" = "#d62728",
  "Viruses"      = "#cc8400",
  "Fungi"        = "#b47dcc",
  "Parasites"    = "#2d7a2d",
  "Other"        = "#888888"
)

# Keys match get_category() output.
category_detail_colors <- c(
  "POPS Bacteria"     = "#08519c",
  "POPS Fungi"        = "#b47dcc",
  "POPS DNA virus"    = "#cc8400",
  "POPS Mycobacteria" = "#d62728",
  "POPS Parasites"    = "#2d7a2d",
  "Other Bacteria"    = "#6baed6",
  "Other Fungi"       = "#d4a0f0",
  "Other DNA virus"   = "#f4c36b"
)

forest_theme <- theme_minimal() +
  theme(
    axis.text.y      = element_text(size = 9),
    axis.text.x      = element_text(size = 9),
    axis.title.x     = element_text(size = 9),
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    plot.margin      = margin(5, 10, 5, 5)
  )

# =============================================================================
# ORGANISM-LEVEL LONG FORMAT (all 145 patients)
# =============================================================================
sot_long <- bind_rows(lapply(1:10, function(i) {
  sot %>%
    select(
      `Patient ID`,
      `Any Positive Impact`,
      `Positive Impact and/or POPS Organism`,
      `ID Recommending Test`,
      `Clinical Indications`,
      `Organism Types`,
      organism = all_of(paste0("Organism ", i)),
      impact   = all_of(paste0("Impact ",   i))
    ) %>%
    mutate(org_num = i)
})) %>%
  filter(!is.na(organism) & trimws(organism) != "" & organism != "nan") %>%
  mutate(
    organism = trimws(organism),
    genus    = as_genus(organism),
    label    = as_label(genus),
    category = as_type(genus),
    useful   = as.integer(sapply(impact, is_positive_impact))
  )

sot_org <- sot_long %>%
  mutate(
    is_pops_organism = as_pops(genus),
    category_detail  = as_category(genus)
  )

sot_org_141 <- sot_org %>%
  filter(!`Patient ID` %in% uninterpretable_ids)

analysis_data_c <- sot_org_141 %>%
  filter(!category_detail %in% c("POPS Parasites", "ssRNA virus"))

cat("Category detail distribution (141-patient set):\n")
print(table(sot_org_141$category_detail, useNA = "ifany"))

# =============================================================================
# TABLE 2 BUILDER (previously Table 1)
# =============================================================================
build_table1 <- function(df_input, group_col) {
  data  <- as.data.frame(df_input)
  grp   <- data[[group_col]]
  d_yes <- data[grp == "Yes", ]
  d_no  <- data[grp == "No",  ]
  n_yes <- sum(grp == "Yes", na.rm = TRUE)
  n_no  <- sum(grp == "No",  na.rm = TRUE)
  
  rows <- list()
  add_row <- function(label, yes_val, no_val, p_val = "-", indent = FALSE) {
    rows[[length(rows) + 1]] <<- data.frame(
      Variable = ifelse(indent, paste0("  ", label), label),
      Yes = yes_val, No = no_val, P = p_val, stringsAsFactors = FALSE
    )
  }
  
  # Per-category tests for a non-mutually-exclusive block. `header` may be NULL
  # to append categories to a block whose header row already exists.
  add_multi_block <- function(header, items, col) {
    padj <- p.adjust(
      vapply(items, function(nm)
        as.numeric(pval_categorical(has_pattern(data[[col]], nm, items), grp)),
        numeric(1)),
      method = "BH")
    if (!is.null(header)) add_row(header, "", "", "-")
    for (i in seq_along(items)) {
      add_row(items[i],
              fmt_n_pct(has_pattern(d_yes[[col]], items[i], items), n_yes),
              fmt_n_pct(has_pattern(d_no[[col]],  items[i], items), n_no),
              fmt_pval(padj[i]), indent = TRUE)
    }
  }
  
  add_row("N", as.character(n_yes), as.character(n_no))
  
  p_inp <- fmt_pval(pval_categorical(data$Inpatient, grp))
  add_row("Setting (No., %)", "", "", p_inp)
  add_row("Inpatient",
          fmt_n_pct(d_yes$Inpatient == "Inpatient", n_yes),
          fmt_n_pct(d_no$Inpatient  == "Inpatient", n_no), "-", indent = TRUE)
  add_row("Outpatient",
          fmt_n_pct(d_yes$Inpatient == "Outpatient", n_yes),
          fmt_n_pct(d_no$Inpatient  == "Outpatient", n_no), "-", indent = TRUE)
  
  # Age is stored as a 10-year range for de-identification; no median/IQR
  # possible.
  
  p_sex <- fmt_pval(pval_categorical(data$Sex, grp))
  add_row("Female Sex (No., %)",
          fmt_n_pct(d_yes$Sex == "Female", n_yes),
          fmt_n_pct(d_no$Sex  == "Female", n_no), p_sex)
  
  p_race <- fmt_pval(pval_categorical(data$Race, grp))
  add_row("Race (No., %)", "", "", p_race)
  for (nm in c("Asian", "Black", "Native American/Alaska Native",
               "Native Hawaiian/Pacific Islander", "White",
               "Other/Unknown", "Multiple")) {
    add_row(nm,
            fmt_n_pct(d_yes$Race == nm, n_yes),
            fmt_n_pct(d_no$Race  == nm, n_no), "-", indent = TRUE)
  }
  
  p_days <- fmt_pval(pval_continuous(as.numeric(data$`Days From Transplant`), grp))
  add_row("Days from transplant to test (Median, IQR)",
          fmt_median_iqr(d_yes$`Days From Transplant`),
          fmt_median_iqr(d_no$`Days From Transplant`), p_days)
  
  inp_yes <- d_yes[d_yes$Inpatient == "Inpatient", ]
  inp_no  <- d_no[ d_no$Inpatient  == "Inpatient", ]
  inp_all <- data[data$Inpatient == "Inpatient", ]
  p_adm   <- fmt_pval(pval_continuous(
    as.numeric(inp_all$`Days From Admission to Test`), inp_all[[group_col]]))
  add_row("Days from admission to test, inpatients (Median, IQR)",
          fmt_median_iqr(inp_yes$`Days From Admission to Test`),
          fmt_median_iqr(inp_no$`Days From Admission to Test`), p_adm)
  
  add_row("Turnaround time, days (Median, IQR)",
          fmt_median_iqr(d_yes$`Days From Test to Result`),
          fmt_median_iqr(d_no$`Days From Test to Result`),
          fmt_pval(pval_continuous(as.numeric(data$`Days From Test to Result`), grp)))
  
  p_organ <- fmt_pval(pval_categorical(data$`Organs Transplanted`, grp))
  add_row("Transplanted organ(s) (No., %)", "", "", p_organ)
  for (org in c("Heart", "Lung", "Kidney", "Liver", "Islet")) {
    flag_yes <- as.integer(grepl(org, d_yes$`Organs Transplanted`, fixed = TRUE) &
                             !grepl("/", d_yes$`Organs Transplanted`))
    flag_no  <- as.integer(grepl(org, d_no$`Organs Transplanted`,  fixed = TRUE) &
                             !grepl("/", d_no$`Organs Transplanted`))
    add_row(org, fmt_n_pct(flag_yes, n_yes), fmt_n_pct(flag_no, n_no), "-", indent = TRUE)
  }
  add_row("Multi-organ",
          fmt_n_pct(as.integer(grepl("/", d_yes$`Organs Transplanted`)), n_yes),
          fmt_n_pct(as.integer(grepl("/", d_no$`Organs Transplanted`)),  n_no),
          "-", indent = TRUE)
  
  p_is <- fmt_pval(pval_categorical(data$`Any Immunosuppression`, grp))
  add_row("Patient immunosuppression", "", "", "-")
  add_row("Any immunosuppression",
          fmt_n_pct(d_yes$`Any Immunosuppression` == "Yes", n_yes),
          fmt_n_pct(d_no$`Any Immunosuppression`  == "Yes", n_no), p_is, indent = TRUE)
  add_multi_block(NULL,
                  c("Tacrolimus", "Mycophenolate mofetil", "Prednisone (>20 mg/day)",
                    "TNF inhibitor", "B cell inhibitor (rituximab)",
                    "Thymoglobulin (within 3 months)", "Other"),
                  "Immunosuppression Types")
  
  p_abx <- fmt_pval(pval_categorical(data$`Any Antibiotics`, grp))
  add_row("On antibiotics at time of testing (No., %)",
          fmt_n_pct(d_yes$`Any Antibiotics` == "Yes", n_yes),
          fmt_n_pct(d_no$`Any Antibiotics`  == "Yes", n_no), p_abx)
  
  p_pos <- fmt_pval(pval_categorical(data$`Test Result`, grp))
  add_row("Test positive for any organisms (No., %)",
          fmt_n_pct(d_yes$`Test Result` == "Positive", n_yes),
          fmt_n_pct(d_no$`Test Result`  == "Positive", n_no), p_pos)
  
  pops_flag_all <- as.integer(grepl("(POPS)", data$`Organism Types`, fixed = TRUE))
  p_pops <- fmt_pval(pval_categorical(pops_flag_all, grp))
  add_row("Test positive for any POPS organism (No., %)",
          fmt_n_pct(grepl("(POPS)", d_yes$`Organism Types`, fixed = TRUE), n_yes),
          fmt_n_pct(grepl("(POPS)", d_no$`Organism Types`,  fixed = TRUE), n_no), p_pops)
  
  indication_list <- c(
    "Pneumonia in immunocompromised host",
    "High concern for atypical infection",
    "CNS infection",
    "CNS infection/unable to sample brain bx or LP",
    "Deep seated infection",
    "Fever of unclear origin",
    "Sepsis, does not fit into above categories",
    "Neutropenic fever with initial negative workup",
    "Culture negative endovascular infection",
    "Other",
    "Unclear indication from chart review"
  )
  add_multi_block("Test indication (No., %)", indication_list, "Clinical Indications")
  
  p_id <- fmt_pval(pval_categorical(data$`ID Recommending Test`, grp))
  add_row("Test recommended by ID (No., %)",
          fmt_n_pct(d_yes$`ID Recommending Test` == "Yes", n_yes),
          fmt_n_pct(d_no$`ID Recommending Test`  == "Yes", n_no), p_id)
  
  tbl <- do.call(rbind, rows)
  names(tbl)[2:3] <- c(paste0(group_col, " = Yes (n=", n_yes, ")"),
                       paste0(group_col, " = No (n=",  n_no,  ")"))
  tbl
}

cat("\n=== TABLE 2: Any Positive Impact (n=141) ===\n")
table2 <- build_table1(sot_141, "Any Positive Impact")
print(table2, row.names = FALSE)
write.csv(table2, "Outputs/Table2_positive_impact.csv", row.names = FALSE)

# =============================================================================
# FIGURE 1: DIAGNOSIS LOLLIPOP PLOT (all 145)
# =============================================================================
lollipop_colors <- c(
  "Bacteria_mNGS only"                     = "#0D3B7A",
  "Bacteria_mNGS first"                    = "#0D3B7A",
  "Bacteria_CMT first or simultaneous"     = "#0D3B7A",
  "Bacteria_CMT only"                      = "#E8F4FF",
  "Fungi_mNGS only"                        = "#4A0070",
  "Fungi_mNGS first"                       = "#4A0070",
  "Fungi_CMT first or simultaneous"        = "#4A0070",
  "Fungi_CMT only"                         = "#F5E8FF",
  "Mycobacteria_mNGS only"                 = "#7A0000",
  "Mycobacteria_mNGS first"                = "#7A0000",
  "Mycobacteria_CMT first or simultaneous" = "#7A0000",
  "Mycobacteria_CMT only"                  = "#FFE8E8",
  "Viruses_mNGS only"                      = "#7A4500",
  "Viruses_mNGS first"                     = "#7A4500",
  "Viruses_CMT first or simultaneous"      = "#7A4500",
  "Viruses_CMT only"                       = "#FFF5E0",
  "Parasites_mNGS only"                    = "#1A4A00",
  "Parasites_mNGS first"                   = "#1A4A00",
  "Parasites_CMT first or simultaneous"    = "#1A4A00",
  "Parasites_CMT only"                     = "#E8FFE8"
)

cat_levels <- c("Fungi", "Viruses", "Bacteria", "Mycobacteria", "Parasites")
cat_colors <- c(
  "Bacteria"     = "#3A8EE6",
  "Mycobacteria" = "#D62728",
  "Fungi"        = "#9B30D0",
  "Viruses"      = "#F4A736",
  "Parasites"    = "#33A02C"
)

desired_order  <- c("mNGS only", "mNGS first", "CMT first or simultaneous", "CMT only")
method_display <- desired_order

# SOT116 (St. Louis encephalitis, CSF mNGS only) is excluded from Figure 1;
# plasma mNGS was negative.
dx_long <- sot_dot %>%
  select(Patient.ID,
         Diagnosis.1, Diagnosis.1.Method, Diagnosis.2, Diagnosis.2.Method,
         Diagnosis.3, Diagnosis.3.Method, Diagnosis.4, Diagnosis.4.Method,
         Diagnosis.5, Diagnosis.5.Method) %>%
  rename(pid = Patient.ID,
         dx1 = Diagnosis.1, m1 = Diagnosis.1.Method,
         dx2 = Diagnosis.2, m2 = Diagnosis.2.Method,
         dx3 = Diagnosis.3, m3 = Diagnosis.3.Method,
         dx4 = Diagnosis.4, m4 = Diagnosis.4.Method,
         dx5 = Diagnosis.5, m5 = Diagnosis.5.Method) %>%
  pivot_longer(cols = c(dx1, dx2, dx3, dx4, dx5),
               names_to = "dx_num", values_to = "diagnosis_raw") %>%
  mutate(method_raw = case_when(
    dx_num == "dx1" ~ m1, dx_num == "dx2" ~ m2, dx_num == "dx3" ~ m3,
    dx_num == "dx4" ~ m4, dx_num == "dx5" ~ m5
  )) %>%
  select(-m1, -m2, -m3, -m4, -m5) %>%
  filter(!is.na(diagnosis_raw) & trimws(diagnosis_raw) != "" & diagnosis_raw != "nan") %>%
  filter(!grepl("st\\.?\\s*louis", diagnosis_raw, ignore.case = TRUE)) %>%
  mutate(
    diagnosis_raw   = trimws(diagnosis_raw),
    genus           = as_genus(diagnosis_raw),
    diagnosis_clean = as_label(genus),
    category        = as_type(genus),
    method = case_when(
      grepl("mNGS only",    method_raw, ignore.case = TRUE) ~ "mNGS only",
      grepl("mNGS first",   method_raw, ignore.case = TRUE) ~ "mNGS first",
      grepl("simultaneous", method_raw, ignore.case = TRUE) ~ "CMT first or simultaneous",
      grepl("CMT first",    method_raw, ignore.case = TRUE) ~ "CMT first or simultaneous",
      grepl("CMT only",     method_raw, ignore.case = TRUE) ~ "CMT only",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(method))

cat("\n=== DIAGNOSIS EXTRACTION SUMMARY ===\n")
cat("Total diagnoses:",  nrow(dx_long), "\n")
cat("Unique organisms:", n_distinct(dx_long$diagnosis_clean), "\n\n")
cat("Method distribution:\n");   print(table(dx_long$method))
cat("\nCategory distribution:\n"); print(table(dx_long$category))

plot_data_lollipop <- dx_long %>%
  group_by(category, diagnosis_clean, method) %>%
  summarise(n = n(), .groups = "drop") %>%
  complete(nesting(category, diagnosis_clean), method = desired_order,
           fill = list(n = 0)) %>%
  group_by(category, diagnosis_clean) %>%
  mutate(total = sum(n)) %>%
  ungroup() %>%
  mutate(
    method   = factor(as.character(method), levels = rev(desired_order)),
    category = factor(category, levels = cat_levels),
    fill_key = paste0(category, "_", method)
  )

y_order <- c()
for (k in cat_levels) {
  orgs <- plot_data_lollipop %>%
    filter(category == k) %>%
    select(diagnosis_clean, total) %>%
    distinct() %>%
    arrange(desc(total)) %>%
    pull(diagnosis_clean)
  y_order <- c(y_order, orgs)
}

real_levels_ordered <- y_order
n_orgs              <- length(real_levels_ordered)
org_y_pos           <- setNames(seq(1, n_orgs), real_levels_ordered)

cat_positions_lollipop <- lapply(cat_levels, function(k) {
  orgs      <- plot_data_lollipop %>% filter(category == k) %>% pull(diagnosis_clean) %>% unique()
  positions <- org_y_pos[orgs]
  positions[!is.na(positions)]
})
names(cat_positions_lollipop) <- cat_levels

separator_y_lollipop <- sapply(cat_levels[cat_levels != "Parasites"], function(k) {
  max(cat_positions_lollipop[[k]]) + 0.5
})

cat_label_pos_lollipop <- data.frame(
  category = cat_levels,
  y        = sapply(cat_levels, function(k) mean(cat_positions_lollipop[[k]]))
) %>% mutate(category = factor(category, levels = cat_levels))

plot_data_manual <- plot_data_lollipop %>%
  mutate(
    method_order = case_when(
      as.character(method) == "mNGS only"                 ~ 1,
      as.character(method) == "mNGS first"                ~ 2,
      as.character(method) == "CMT first or simultaneous" ~ 3,
      as.character(method) == "CMT only"                  ~ 4
    ),
    y_pos    = org_y_pos[as.character(diagnosis_clean)],
    fill_key = paste0(category, "_", as.character(method))
  ) %>%
  filter(!is.na(y_pos)) %>%
  arrange(diagnosis_clean, method_order) %>%
  group_by(diagnosis_clean) %>%
  mutate(xmax = cumsum(n), xmin = cumsum(n) - n) %>%
  ungroup()

max_n <- max(plot_data_manual$xmax, na.rm = TRUE)

figure1_lollipop <- ggplot(plot_data_manual) +
  geom_rect_pattern(
    aes(xmin = xmin, xmax = xmax, ymin = y_pos - 0.4, ymax = y_pos + 0.4,
        fill = fill_key, pattern = factor(method_order)),
    color = "black", linewidth = 0.2,
    pattern_fill = "white", pattern_colour = "white",
    pattern_density = 0.15, pattern_spacing = 0.015, pattern_angle = 45
  ) +
  geom_segment(
    data = data.frame(yint = separator_y_lollipop),
    aes(x = -Inf, xend = Inf, y = yint, yend = yint),
    color = "gray60", linewidth = 0.5, linetype = "dashed", inherit.aes = FALSE
  ) +
  annotate("text", x = max_n * 1.06, y = cat_label_pos_lollipop$y,
           label = as.character(cat_label_pos_lollipop$category),
           hjust = 0, fontface = "bold.italic", size = 3.5,
           color = cat_colors[as.character(cat_label_pos_lollipop$category)]) +
  scale_fill_manual(values = lollipop_colors, na.value = "transparent", guide = "none") +
  ggpattern::scale_pattern_manual(
    values = c("1" = "none", "2" = "stripe", "3" = "crosshatch", "4" = "none"),
    guide = "none"
  ) +
  scale_y_continuous(breaks = seq_along(real_levels_ordered),
                     labels = real_levels_ordered, trans = "reverse",
                     expand = expansion(mult = c(0.02, 0.01))) +
  scale_x_continuous(breaks = 0:max_n, expand = expansion(mult = c(0, 0.05))) +
  annotate("rect", xmin = c(0, 2.5, 5, 8), xmax = c(2, 4.5, 7.5, 10),
           ymin = -1.8, ymax = -1.2,
           fill  = c("#222222", "#222222", "#222222", "#EEEEEE"),
           color = "black", linewidth = 0.2) +
  annotate("text", x = c(1, 3.5, 6.25, 9), y = -2.2,
           label = method_display, hjust = 0.5, size = 3) +
  annotate("text", x = -0.5, y = -1.5, label = "Detection method:",
           hjust = 1, size = 3, fontface = "bold") +
  labs(x = "Number of cohort diagnoses", y = "") +
  theme_minimal() +
  theme(
    axis.text.y        = element_text(face = "italic", size = 10),
    axis.text.x        = element_text(size = 9),
    axis.title.x       = element_text(size = 10),
    legend.position    = "none",
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.margin        = margin(10, 100, 10, 10)
  ) +
  coord_cartesian(clip = "off", ylim = c(n_orgs + 0.5, -3))

plot_height <- max(10, n_orgs * 0.32 + 2)
print(figure1_lollipop)
ggsave("Outputs/Figure1_diagnosis_lollipop.pdf", figure1_lollipop,
       width = 9, height = plot_height, units = "in")
ggsave("Outputs/Figure1_diagnosis_lollipop.svg", figure1_lollipop,
       width = 9, height = plot_height, units = "in", device = svglite::svglite)

# =============================================================================
# DIAGNOSES MADE BY mNGS ONLY OR mNGS FIRST (Figure 1 cohort; text)
# =============================================================================
mngs_first_only_dx <- dx_long %>%
  filter(method %in% c("mNGS only", "mNGS first")) %>%
  mutate(
    method   = factor(method, levels = c("mNGS only", "mNGS first")),
    is_pops  = as_pops(genus),
    pid_num  = as.integer(sub("^SOT", "", pid))
  ) %>%
  arrange(method, pid_num) %>%
  select(`Patient ID` = pid,
         Diagnosis = diagnosis_raw,
         `Diagnosis (as in Figure 1)` = diagnosis_clean,
         Category = category,
         POPS = is_pops,
         `How Diagnosis Was Made` = method)

cat("\n=== mNGS-ONLY AND mNGS-FIRST DIAGNOSES ===\n")
cat("Total:", nrow(mngs_first_only_dx), "of", nrow(dx_long), "diagnoses",
    sprintf("(%.1f%%)", 100 * nrow(mngs_first_only_dx) / nrow(dx_long)), "\n")
print(table(mngs_first_only_dx$`How Diagnosis Was Made`))
cat("\nPOPS diagnoses among these:", sum(mngs_first_only_dx$POPS), "\n\n")
print(as.data.frame(mngs_first_only_dx), row.names = FALSE, right = FALSE)
write.csv(mngs_first_only_dx, "Outputs/mNGS_first_or_only_diagnoses.csv",
          row.names = FALSE)

# =============================================================================
# FIGURE 2: CLINICAL UTILITY BY ORGANISM (n=141)
# =============================================================================
cont_table_a <- table(
  "Positive Impact" = sot_org_141$useful,
  "POPS"            = sot_org_141$is_pops_organism
)
fisher_a <- fisher.test(cont_table_a)
p_text_a <- ifelse(fisher_a$p.value < 0.001, "P < 0.001",
                   paste0("P = ", sprintf("%.3f", fisher_a$p.value)))

plot_a <- sot_org_141 %>%
  mutate(useful_label = ifelse(useful == 1, "Yes", "No"),
         pops_label   = ifelse(is_pops_organism, "Yes", "No")) %>%
  count(useful_label, pops_label) %>%
  group_by(pops_label) %>%
  mutate(total = sum(n), pct = round(n / total * 100, 1),
         label = paste0(n, "\n(", pct, "%)")) %>%
  ungroup()

figure2_panel_a <- ggplot(plot_a, aes(x = useful_label, y = pops_label, fill = pct)) +
  geom_tile(color = "white", linewidth = 2) +
  geom_text(aes(label = label), size = 4, fontface = "bold") +
  annotate("text", x = 1.5, y = 2.6, label = p_text_a,
           size = 3.5, fontface = "italic", color = "gray30", hjust = 0.5) +
  scale_fill_gradient(low = "#d1e5f0", high = "#08519c", guide = "none") +
  labs(x = "Positive Clinical Impact", y = "POPS") +
  theme_minimal() +
  theme(axis.text = element_text(size = 9), axis.title = element_text(size = 9),
        legend.position = "none", panel.grid = element_blank(),
        plot.margin = margin(15, 10, 5, 10)) +
  coord_cartesian(clip = "off")
ggsave("Outputs/Figure2_panel_a.svg", figure2_panel_a, width = 7, height = 5.5, units = "cm")

calculate_or_organism <- function(gn, data) {
  data <- data %>% mutate(has_org = as.integer(genus == gn))
  tryCatch({
    ct <- table(data$has_org, data$useful)
    if (nrow(ct) < 2 | ncol(ct) < 2)
      return(tibble(OR = NA, lower_CI = NA, upper_CI = NA, p_value = NA))
    ft <- fisher.test(ct)
    tibble(OR = ft$estimate, lower_CI = ft$conf.int[1],
           upper_CI = ft$conf.int[2], p_value = ft$p.value)
  }, error = function(e) tibble(OR = NA, lower_CI = NA, upper_CI = NA, p_value = NA))
}

frequent_organisms <- sot_org_141 %>%
  count(genus) %>% filter(n >= 3) %>% pull(genus)

or_results_b_raw <- sot_org_141 %>%
  filter(genus %in% frequent_organisms) %>%
  group_by(genus, label, category) %>%
  summarise(total = n(), useful_count = sum(useful), .groups = "drop") %>%
  rowwise() %>%
  mutate(stats = list(calculate_or_organism(genus, sot_org_141))) %>%
  unnest(stats) %>%
  ungroup() %>%
  rename(p_value_raw = p_value)

or_results_b <- or_results_b_raw %>%
  mutate(
    p_value_adj = p.adjust(p_value_raw, method = "BH"),
    OR_display = case_when(
      is.infinite(OR) & OR > 0 ~ 60, is.infinite(OR) & OR < 0 ~ 0.1,
      OR == 0 | OR < 0.1 ~ 0.1, TRUE ~ OR),
    lower_CI_display = case_when(is.infinite(lower_CI) | lower_CI < 0.1 ~ 0.1, TRUE ~ lower_CI),
    upper_CI_display = case_when(is.infinite(upper_CI) | upper_CI > 60 ~ 60, TRUE ~ upper_CI),
    fill_color = case_when(p_value_adj < 0.05 ~ as.character(category), TRUE ~ "white"),
    p_label = case_when(
      p_value_adj < 0.001 ~ "P<0.001",
      p_value_adj < 0.01  ~ paste0("P=", sprintf("%.3f", p_value_adj)),
      p_value_adj < 0.05  ~ paste0("P=", sprintf("%.2f",  p_value_adj)),
      TRUE                ~ ""
    ),
  ) %>%
  arrange(OR_display) %>%
  mutate(label = factor(label, levels = label))

n_organisms <- nrow(or_results_b)

figure2_panel_b <- ggplot(or_results_b, aes(y = label, x = OR_display, color = category)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.8) +
  geom_errorbarh(aes(xmin = lower_CI_display, xmax = upper_CI_display),
                 height = 0.2, linewidth = 0.4, alpha = 0.5) +
  geom_point(aes(size = total, fill = fill_color), shape = 21, stroke = 1.5) +
  geom_text(aes(x = upper_CI_display, label = p_label),
            hjust = -0.15, size = 2.8, fontface = "italic") +
  annotate("segment", x = 0.55, xend = 0.15,
           y = n_organisms + 1.5, yend = n_organisms + 1.5,
           arrow = arrow(length = unit(0.3, "cm"), type = "closed"),
           color = "gray30", linewidth = 1) +
  annotate("text", x = 0.3, y = n_organisms + 2.2, label = "Negative/Neutral",
           hjust = 0.5, size = 3, fontface = "bold", color = "gray30") +
  annotate("segment", x = 1.8, xend = 6,
           y = n_organisms + 1.5, yend = n_organisms + 1.5,
           arrow = arrow(length = unit(0.3, "cm"), type = "closed"),
           color = "gray30", linewidth = 1) +
  annotate("text", x = 3.5, y = n_organisms + 2.2, label = "Positive",
           hjust = 0.5, size = 3, fontface = "bold", color = "gray30") +
  scale_color_manual(values = category_colors) +
  scale_fill_manual(values = c(category_colors, "white" = "white"), guide = "none") +
  scale_size_continuous(range = c(3, 14)) +
  scale_x_continuous(trans = "log10",
                     breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 60),
                     labels = c("0.1", "0.2", "0.5", "1", "2", "5", "10", "20", ">20"),
                     limits = c(0.1, 60)) +
  coord_cartesian(clip = "off", ylim = c(0.5, n_organisms + 3)) +
  labs(x = "Odds Ratio (log scale)", y = "") +
  forest_theme +
  theme(plot.margin = margin(5, 40, 5, 5))
ggsave("Outputs/Figure2_panel_b.svg", figure2_panel_b, width = 10, height = 14, units = "cm")

calc_or_category_detail <- function(cat_name, data) {
  data <- data %>% mutate(has_cat = as.integer(category_detail == cat_name))
  tryCatch({
    ct <- table(data$has_cat, data$useful)
    if (nrow(ct) < 2 | ncol(ct) < 2)
      return(tibble(OR = NA, lower_CI = NA, upper_CI = NA, p_value = NA))
    ft <- fisher.test(ct)
    tibble(OR = ft$estimate, lower_CI = ft$conf.int[1],
           upper_CI = ft$conf.int[2], p_value = ft$p.value)
  }, error = function(e) tibble(OR = NA, lower_CI = NA, upper_CI = NA, p_value = NA))
}

category_detail_results_raw <- analysis_data_c %>%
  group_by(category_detail) %>%
  summarise(total = n(), useful_count = sum(useful), .groups = "drop") %>%
  rowwise() %>%
  mutate(stats = list(calc_or_category_detail(category_detail, analysis_data_c))) %>%
  unnest(stats) %>%
  ungroup() %>%
  rename(p_value_raw = p_value)

category_detail_results <- category_detail_results_raw %>%
  mutate(
    p_value_adj = p.adjust(p_value_raw, method = "BH"),
    p_label = case_when(
      p_value_adj < 0.001 ~ "P<0.001",
      p_value_adj < 0.01  ~ paste0("P=", sprintf("%.3f", p_value_adj)),
      p_value_adj < 0.05  ~ paste0("P=", sprintf("%.2f",  p_value_adj)),
      TRUE                ~ ""
    ),
    OR_display       = case_when(is.infinite(OR) & OR > 0 ~ 20, OR < 0.1 | OR == 0 ~ 0.1, TRUE ~ OR),
    lower_CI_display = case_when(is.infinite(lower_CI) | lower_CI < 0.1 ~ 0.1, TRUE ~ lower_CI),
    upper_CI_display = case_when(is.infinite(upper_CI) | upper_CI > 20 ~ 20, TRUE ~ upper_CI),
    fill_color = ifelse(p_value_adj < 0.05,
                        category_detail_colors[as.character(category_detail)], "white")
  ) %>%
  arrange(OR_display) %>%
  mutate(category_detail = factor(category_detail, levels = category_detail))

n_cat <- nrow(category_detail_results)

figure2_panel_c <- ggplot(category_detail_results, aes(y = category_detail, x = OR_display)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.8) +
  geom_errorbarh(aes(xmin = lower_CI_display, xmax = upper_CI_display, color = category_detail),
                 height = 0.15, linewidth = 0.8, alpha = 0.7) +
  geom_point(aes(size = total, fill = fill_color, color = category_detail),
             shape = 21, stroke = 1.5) +
  scale_fill_identity() +
  scale_color_manual(values = category_detail_colors, guide = "none") +
  geom_text(aes(x = upper_CI_display, label = p_label),
            hjust = -0.15, size = 2.8, fontface = "italic") +
  annotate("segment", x = 0.55, xend = 0.15, y = n_cat + 1.2, yend = n_cat + 1.2,
           arrow = arrow(length = unit(0.25, "cm"), type = "closed"),
           color = "gray30", linewidth = 0.8) +
  annotate("text", x = 0.3, y = n_cat + 1.8, label = "Negative/Neutral",
           hjust = 0.5, size = 2.8, fontface = "bold", color = "gray30") +
  annotate("segment", x = 1.8, xend = 6, y = n_cat + 1.2, yend = n_cat + 1.2,
           arrow = arrow(length = unit(0.25, "cm"), type = "closed"),
           color = "gray30", linewidth = 0.8) +
  annotate("text", x = 3.5, y = n_cat + 1.8, label = "Positive",
           hjust = 0.5, size = 2.8, fontface = "bold", color = "gray30") +
  scale_size_continuous(range = c(3, 12)) +
  scale_x_continuous(trans = "log10",
                     breaks = c(0.1, 0.5, 1, 2, 5, 10, 20),
                     labels = c("0.1", "0.5", "1", "2", "5", "10", ">10"),
                     limits = c(0.08, 35)) +
  coord_cartesian(ylim = c(0.5, n_cat + 2.5), clip = "off") +
  labs(x = "Odds Ratio (log scale)", y = "") +
  forest_theme +
  theme(axis.text.y = element_text(size = 9, face = "bold"),
        axis.text.x = element_text(size = 9),
        plot.margin = margin(5, 35, 5, 5))
ggsave("Outputs/Figure2_panel_c.svg", figure2_panel_c, width = 9, height = 7.5, units = "cm")
cat("Saved: Figure2_panel_a / _b / _c\n")

# =============================================================================
# IMPACT SUMMARY: ORGANISM- AND TEST-LEVEL (n = 141; Supp Figure 3 and text)
#   (1) Organisms with interpretable impact, by impact group
#       (positive / neutral / negative, or mixed if >1 group was assigned)
#   (2) Tests (one per patient) by impact group, combining all organisms on
#       the test, or the negative-test impact for negative tests
#   (3) Organisms and tests with each specific impact category
#       (not mutually exclusive; one organism/test can have several)
#   (4) Polymicrobial tests (>= 2 organisms) by impact group
# =============================================================================
impact_categories <- tribble(
  ~pattern,                                   ~category,                                   ~group,
  "Change in therapy",                        "Change in therapy",                         "Positive",
  "Procedure done",                           "Procedure performed",                       "Positive",
  "Procedure avoided",                        "Procedure avoided",                         "Positive",
  "infection prevention intervention",        "Infection prevention intervention",         "Positive",
  "clinically irrelevant",                    "New organism, clinically irrelevant",       "Neutral",
  "negative result; no change",               "Negative result, no change",                "Neutral",
  "known diagnosis",                          "Reflected known diagnosis by CMT",          "Neutral",
  "Unnecessary Treatment",                    "Unnecessary treatment",                     "Negative",
  "Unnecessary diagnostic investigations",    "Unnecessary investigations/procedures",     "Negative"
)

# One row per unit (organism or test) x impact category assigned
explode_impacts <- function(df, impact_col) {
  df %>%
    mutate(impact_text = as.character(.data[[impact_col]])) %>%
    filter(!is.na(impact_text), str_trim(impact_text) != "",
           !str_detect(impact_text, fixed("Unable to assess"))) %>%
    crossing(impact_categories) %>%
    filter(str_detect(impact_text, fixed(pattern, ignore_case = TRUE))) %>%
    select(-pattern)
}

group_label <- function(groups) {
  g <- unique(groups)
  if (length(g) == 1) g else "Mixed"
}

# Organism level
org_long <- bind_rows(lapply(1:10, function(i) {
  sot_141 %>%
    transmute(`Patient ID`, organism_num = i,
              organism = as.character(.data[[paste0("Organism ", i)]]),
              impact   = .data[[paste0("Impact ", i)]])
})) %>%
  filter(!is.na(organism), str_trim(organism) != "")

org_impacts <- explode_impacts(org_long, "impact")

# Guard: every non-empty, assessable impact string must map to >=1 category
unmatched <- org_long %>%
  filter(!is.na(impact), str_trim(impact) != "", !str_detect(impact, fixed("Unable to assess"))) %>%
  anti_join(org_impacts, by = c("Patient ID", "organism_num"))
if (nrow(unmatched) > 0) { print(unmatched); stop("Unrecognized organism impact text (see above).") }

org_groups <- org_impacts %>%
  group_by(`Patient ID`, organism_num) %>%
  summarise(group = group_label(group), .groups = "drop")

# Test level (one test per patient)
neg_test_impacts <- sot_141 %>%
  filter(`Test Result` == "Negative") %>%
  select(`Patient ID`, `Negative Test Impact`) %>%
  explode_impacts("Negative Test Impact")

test_impacts <- bind_rows(
  org_impacts %>% select(`Patient ID`, category, group),
  neg_test_impacts %>% select(`Patient ID`, category, group))

test_groups <- test_impacts %>%
  group_by(`Patient ID`) %>%
  summarise(groups_present = paste(intersect(c("Positive", "Neutral", "Negative"), group),
                                   collapse = " + "),
            group = group_label(group),
            .groups = "drop")

missing_tests <- setdiff(sot_141$`Patient ID`, test_groups$`Patient ID`)
if (length(missing_tests) > 0) cat("Tests with no assessable impact:", missing_tests, "\n")

# Output tables
fmt <- function(n, d) sprintf("%d (%.1f%%)", n, 100 * n / d)
group_levels <- c("Positive", "Neutral", "Negative", "Mixed")
n_org  <- nrow(org_groups)
n_test <- nrow(test_groups)

by_group <- tibble(Group = group_levels) %>%
  left_join(count(org_groups,  group, name = "org_n"),  by = c("Group" = "group")) %>%
  left_join(count(test_groups, group, name = "test_n"), by = c("Group" = "group")) %>%
  mutate(across(c(org_n, test_n), ~ coalesce(.x, 0L)),
         Organisms = fmt(org_n, n_org), Tests = fmt(test_n, n_test)) %>%
  select(`Impact group` = Group, Organisms, Tests)

by_category <- impact_categories %>%
  select(group, category) %>%
  left_join(org_impacts %>% distinct(`Patient ID`, organism_num, category) %>%
              count(category, name = "org_n"), by = "category") %>%
  left_join(test_impacts %>% distinct(`Patient ID`, category) %>%
              count(category, name = "test_n"), by = "category") %>%
  mutate(across(c(org_n, test_n), ~ coalesce(.x, 0L)),
         Organisms = fmt(org_n, n_org), Tests = fmt(test_n, n_test)) %>%
  select(`Impact group` = group, `Impact category` = category, Organisms, Tests)

mixed_detail <- test_groups %>% filter(group == "Mixed") %>% count(groups_present, name = "Tests")

polymicrobial <- test_groups %>%
  left_join(org_long %>% count(`Patient ID`, name = "n_org"), by = "Patient ID") %>%
  filter(coalesce(n_org, 0L) >= 2) %>%
  count(groups_present, name = "Tests")

cat("\n=== IMPACT BY GROUP ===\n")
cat("Organisms with interpretable impact:", n_org,
    "| Tests with interpretable impact:", n_test, "\n")
print(as.data.frame(by_group), row.names = FALSE, right = FALSE)
cat("\nMixed tests, by combination of groups:\n")
print(as.data.frame(mixed_detail), row.names = FALSE, right = FALSE)
cat("\nTests with any positive impact (should match Any Positive Impact):",
    sum(str_detect(test_groups$groups_present, "Positive")),
    "| Any Positive Impact == Yes:", sum(sot_141$`Any Positive Impact` == "Yes"), "\n")
cat("\nPolymicrobial tests (>=2 organisms):", sum(polymicrobial$Tests), "\n")
print(as.data.frame(polymicrobial), row.names = FALSE, right = FALSE)
cat("\n=== IMPACT BY CATEGORY (not mutually exclusive) ===\n")
print(as.data.frame(by_category), row.names = FALSE, right = FALSE)

write.csv(by_group,      "Outputs/impact_by_group.csv",          row.names = FALSE)
write.csv(by_category,   "Outputs/impact_by_category.csv",       row.names = FALSE)
write.csv(polymicrobial, "Outputs/impact_polymicrobial_tests.csv", row.names = FALSE)

# Per-organism and per-test impact flags (used by Supp Figure 5 and the
# threshold breakdown below)
sot_org_141 <- sot_org_141 %>%
  mutate(org_negative = as.integer(grepl("Negative Impact", impact, fixed = TRUE)),
         org_group = case_when(useful == 1       ~ "Positive",
                               org_negative == 1 ~ "Negative",
                               TRUE              ~ "Neutral"))
stopifnot(`An organism has both positive and negative impact` =
            !any(sot_org_141$useful == 1 & sot_org_141$org_negative == 1))

test_impact <- sot %>%
  select(`Patient ID`) %>%
  left_join(test_groups %>% select(`Patient ID`, groups_present), by = "Patient ID") %>%
  mutate(groups_present = ifelse(`Patient ID` %in% uninterpretable_ids,
                                 "Not assessable", groups_present))

# =============================================================================
# SUPPLEMENTARY FIGURE 5: FIGURE 2 RESTRICTED TO POSITIVE vs NEUTRAL IMPACT
# Negative-impact organisms are excluded; otherwise identical to Figure 2.
# =============================================================================
fisher_or <- function(ct) {
  if (nrow(ct) < 2 | ncol(ct) < 2)
    return(tibble(OR = NA, lower_CI = NA, upper_CI = NA, p_value = NA))
  ft <- fisher.test(ct)
  tibble(OR = ft$estimate, lower_CI = ft$conf.int[1], upper_CI = ft$conf.int[2],
         p_value = ft$p.value)
}

p_lab <- function(p) case_when(p < 0.001 ~ "P<0.001",
                               p < 0.01  ~ paste0("P=", sprintf("%.3f", p)),
                               p < 0.05  ~ paste0("P=", sprintf("%.2f", p)),
                               TRUE      ~ "")

build_fig2_variant <- function(org_data, outcome_label, left_label, right_label, prefix) {
  # org_data must contain a binary `outcome` column (1 = right_label)
  
  # Panel A: POPS x outcome
  fa <- fisher.test(table(org_data$outcome, org_data$is_pops_organism))
  p_text <- ifelse(fa$p.value < 0.001, "P < 0.001", paste0("P = ", sprintf("%.3f", fa$p.value)))
  plot_a <- org_data %>%
    mutate(out_label = ifelse(outcome == 1, "Yes", "No"),
           pops_label = ifelse(is_pops_organism, "Yes", "No")) %>%
    count(out_label, pops_label) %>%
    group_by(pops_label) %>%
    mutate(pct = round(n / sum(n) * 100, 1), label = paste0(n, "\n(", pct, "%)")) %>%
    ungroup()
  panel_a <- ggplot(plot_a, aes(x = out_label, y = pops_label, fill = pct)) +
    geom_tile(color = "white", linewidth = 2) +
    geom_text(aes(label = label), size = 4, fontface = "bold") +
    annotate("text", x = 1.5, y = 2.6, label = p_text, size = 3.5,
             fontface = "italic", color = "gray30") +
    scale_fill_gradient(low = "#d1e5f0", high = "#08519c", guide = "none") +
    labs(x = outcome_label, y = "POPS") +
    theme_minimal() +
    theme(axis.text = element_text(size = 9), axis.title = element_text(size = 9),
          panel.grid = element_blank(), plot.margin = margin(15, 10, 5, 10)) +
    coord_cartesian(clip = "off")
  
  # Panel B: per-genus OR (genera seen >= 3 times in this subset)
  freq <- org_data %>% count(genus) %>% filter(n >= 3) %>% pull(genus)
  res_b <- org_data %>%
    filter(genus %in% freq) %>%
    group_by(genus, label, category) %>%
    summarise(total = n(), .groups = "drop") %>%
    rowwise() %>%
    mutate(stats = list(fisher_or(table(as.integer(org_data$genus == genus), org_data$outcome)))) %>%
    unnest(stats) %>% ungroup() %>%
    mutate(p_adj = p.adjust(p_value, method = "BH"),
           OR_d  = case_when(is.na(OR) ~ NA_real_, is.infinite(OR) ~ 60, OR < 0.1 ~ 0.1, TRUE ~ OR),
           lo_d  = pmax(coalesce(lower_CI, 0.1), 0.1),
           hi_d  = pmin(ifelse(is.infinite(upper_CI), 60, upper_CI), 60),
           fill_color = ifelse(!is.na(p_adj) & p_adj < 0.05, as.character(category), "white"),
           p_label = p_lab(p_adj)) %>%
    filter(!is.na(OR_d)) %>%
    arrange(OR_d) %>%
    mutate(label = factor(label, levels = unique(label)))
  nb <- nrow(res_b)
  panel_b <- ggplot(res_b, aes(y = label, x = OR_d, color = category)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.8) +
    geom_errorbarh(aes(xmin = lo_d, xmax = hi_d), height = 0.2, linewidth = 0.4, alpha = 0.5) +
    geom_point(aes(size = total, fill = fill_color), shape = 21, stroke = 1.5) +
    geom_text(aes(x = hi_d, label = p_label), hjust = -0.15, size = 2.8, fontface = "italic") +
    annotate("segment", x = 0.55, xend = 0.15, y = nb + 1.5, yend = nb + 1.5,
             arrow = arrow(length = unit(0.3, "cm"), type = "closed"), color = "gray30", linewidth = 1) +
    annotate("text", x = 0.3, y = nb + 2.2, label = left_label, size = 3, fontface = "bold", color = "gray30") +
    annotate("segment", x = 1.8, xend = 6, y = nb + 1.5, yend = nb + 1.5,
             arrow = arrow(length = unit(0.3, "cm"), type = "closed"), color = "gray30", linewidth = 1) +
    annotate("text", x = 3.5, y = nb + 2.2, label = right_label, size = 3, fontface = "bold", color = "gray30") +
    scale_color_manual(values = category_colors) +
    scale_fill_manual(values = c(category_colors, "white" = "white"), guide = "none") +
    scale_size_continuous(range = c(3, 14)) +
    scale_x_continuous(trans = "log10", breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 60),
                       labels = c("0.1", "0.2", "0.5", "1", "2", "5", "10", "20", ">20"),
                       limits = c(0.1, 60)) +
    coord_cartesian(clip = "off", ylim = c(0.5, nb + 3)) +
    labs(x = "Odds Ratio (log scale)", y = "") +
    forest_theme + theme(plot.margin = margin(5, 40, 5, 5))
  
  # Panel C: per-category OR (POPS parasites and ssRNA viruses excluded, as in Fig 2C)
  dc <- org_data %>% filter(!category_detail %in% c("POPS Parasites", "ssRNA virus"))
  res_c <- dc %>%
    group_by(category_detail) %>%
    summarise(total = n(), .groups = "drop") %>%
    rowwise() %>%
    mutate(stats = list(fisher_or(table(as.integer(dc$category_detail == category_detail), dc$outcome)))) %>%
    unnest(stats) %>% ungroup() %>%
    mutate(p_adj = p.adjust(p_value, method = "BH"),
           OR_d  = case_when(is.na(OR) ~ NA_real_, is.infinite(OR) ~ 20, OR < 0.1 ~ 0.1, TRUE ~ OR),
           lo_d  = pmax(coalesce(lower_CI, 0.1), 0.1),
           hi_d  = pmin(ifelse(is.infinite(upper_CI), 20, upper_CI), 20),
           fill_color = ifelse(!is.na(p_adj) & p_adj < 0.05,
                               category_detail_colors[as.character(category_detail)], "white"),
           p_label = p_lab(p_adj)) %>%
    filter(!is.na(OR_d)) %>%
    arrange(OR_d) %>%
    mutate(category_detail = factor(category_detail, levels = category_detail))
  nc <- nrow(res_c)
  panel_c <- ggplot(res_c, aes(y = category_detail, x = OR_d)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.8) +
    geom_errorbarh(aes(xmin = lo_d, xmax = hi_d, color = category_detail),
                   height = 0.15, linewidth = 0.8, alpha = 0.7) +
    geom_point(aes(size = total, fill = fill_color, color = category_detail), shape = 21, stroke = 1.5) +
    scale_fill_identity() +
    scale_color_manual(values = category_detail_colors, guide = "none") +
    geom_text(aes(x = hi_d, label = p_label), hjust = -0.15, size = 2.8, fontface = "italic") +
    annotate("segment", x = 0.55, xend = 0.15, y = nc + 1.2, yend = nc + 1.2,
             arrow = arrow(length = unit(0.25, "cm"), type = "closed"), color = "gray30", linewidth = 0.8) +
    annotate("text", x = 0.3, y = nc + 1.8, label = left_label, size = 2.8, fontface = "bold", color = "gray30") +
    annotate("segment", x = 1.8, xend = 6, y = nc + 1.2, yend = nc + 1.2,
             arrow = arrow(length = unit(0.25, "cm"), type = "closed"), color = "gray30", linewidth = 0.8) +
    annotate("text", x = 3.5, y = nc + 1.8, label = right_label, size = 2.8, fontface = "bold", color = "gray30") +
    scale_size_continuous(range = c(3, 12)) +
    scale_x_continuous(trans = "log10", breaks = c(0.1, 0.5, 1, 2, 5, 10, 20),
                       labels = c("0.1", "0.5", "1", "2", "5", "10", ">10"), limits = c(0.08, 35)) +
    coord_cartesian(ylim = c(0.5, nc + 2.5), clip = "off") +
    labs(x = "Odds Ratio (log scale)", y = "") +
    forest_theme + theme(axis.text.y = element_text(size = 9, face = "bold"),
                         plot.margin = margin(5, 35, 5, 5))
  
  ggsave(paste0(prefix, "_panel_a.svg"), panel_a, width = 7,  height = 5.5, units = "cm")
  ggsave(paste0(prefix, "_panel_b.svg"), panel_b, width = 10, height = 14,  units = "cm")
  ggsave(paste0(prefix, "_panel_c.svg"), panel_c, width = 9,  height = 7.5, units = "cm")
  
  cat(sprintf("\n%s: %d organisms (%d %s); panel A Fisher %s\n", basename(prefix),
              nrow(org_data), sum(org_data$outcome), right_label, p_text))
  write.csv(bind_rows(
    res_b %>% transmute(level = "Genus", group = as.character(label), total,
                        OR, lower_CI, upper_CI, p_value, p_adj),
    res_c %>% transmute(level = "Category", group = as.character(category_detail), total,
                        OR, lower_CI, upper_CI, p_value, p_adj)),
    paste0(prefix, "_ORs.csv"), row.names = FALSE)
  invisible(list(a = panel_a, b = panel_b, c = panel_c))
}

supp_fig5 <- build_fig2_variant(
  sot_org_141 %>% filter(org_group != "Negative") %>%
    mutate(outcome = as.integer(org_group == "Positive")),
  outcome_label = "Positive Clinical Impact (vs Neutral)",
  left_label = "Neutral", right_label = "Positive",
  prefix = "Outputs/SuppFig5_positive_vs_neutral")

# =============================================================================
# VERSA SCORE SETUP (Figure 3, Supp Figure 6)
# =============================================================================
pops_eng_ids <- c("SOT57", "SOT59", "SOT60", "SOT61")  # POPS diagnosis prompt
util_eng_ids <- c("SOT3",  "SOT57", "SOT59", "SOT61")  # Clinical utility prompt

# Returns TRUE if any POPS organism is among the final adjudicated diagnoses
# (regardless of whether mNGS detected it), and assigns a single category using
# the legend hierarchy: Fungi > Mycobacteria > Bacteria > Viruses > Parasites.
get_pops_diagnosis_info <- function(diag_strings) {
  diag_strings <- diag_strings[
    !is.na(diag_strings) & trimws(diag_strings) != "" & diag_strings != "nan"
  ]
  if (length(diag_strings) == 0) return(list(has_pops = FALSE, cat = "None"))
  
  genera <- as_genus(diag_strings)
  pops   <- genera[as_pops(genera)]
  if (length(pops) == 0) return(list(has_pops = FALSE, cat = "None"))
  
  types <- as_type(pops)
  for (k in c("Fungi", "Mycobacteria", "Bacteria", "Viruses", "Parasites")) {
    if (k %in% types) return(list(has_pops = TRUE, cat = k))
  }
  list(has_pops = TRUE, cat = "None")
}

sot_versa <- sot %>%
  mutate(
    pops_median = apply(cbind(`POPS Diagnosis Versa Score 1`,
                              `POPS Diagnosis Versa Score 2`,
                              `POPS Diagnosis Versa Score 3`), 1,
                        function(x) median(x, na.rm = TRUE)),
    util_median = apply(cbind(`Clinical Utility Versa Score 1`,
                              `Clinical Utility Versa Score 2`,
                              `Clinical Utility Versa Score 3`), 1,
                        function(x) median(x, na.rm = TRUE)),
    utility_outcome = as.integer(`Any Positive Impact` == "Yes")
  ) %>%
  rowwise() %>%
  mutate(
    pops_dx_info = list(get_pops_diagnosis_info(c(
      `Diagnosis 1`, `Diagnosis 2`, `Diagnosis 3`, `Diagnosis 4`, `Diagnosis 5`
    ))),
    has_pops_diagnosis = pops_dx_info$has_pops,
    pops_dx_category   = pops_dx_info$cat
  ) %>%
  ungroup() %>%
  select(-pops_dx_info) %>%
  mutate(pops_outcome = as.integer(has_pops_diagnosis))

cat("\n=== POPS DIAGNOSIS COUNT ===\n")
cat("Full cohort (n=145): ", sum(sot_versa$pops_outcome == 1, na.rm = TRUE), "\n")
cat("Excluding prompt-eng + missing score (GPT-4o cohort): ",
    sum(sot_versa$pops_outcome == 1 & !sot_versa$`Patient ID` %in% pops_eng_ids &
          !is.na(sot_versa$pops_median), na.rm = TRUE), "\n\n")

sot_pops <- sot_versa %>%
  filter(!`Patient ID` %in% pops_eng_ids, !is.na(pops_median)) %>%
  mutate(pops_cat = if_else(pops_outcome == 1, pops_dx_category, "None"))

sot_util_pops <- sot_versa %>%
  filter(!`Patient ID` %in% pops_eng_ids,
         !`Patient ID` %in% uninterpretable_ids,
         !is.na(pops_median)) %>%
  mutate(utility_cat = if_else(pops_outcome == 1, pops_dx_category, "None"))

sot_util_new <- sot_versa %>%
  filter(!`Patient ID` %in% util_eng_ids,
         !`Patient ID` %in% uninterpretable_ids,
         !is.na(util_median)) %>%
  mutate(utility_cat = if_else(pops_outcome == 1, pops_dx_category, "None"))

cat("Fig 3 Panel A (POPS prompt -> POPS dx): n =", nrow(sot_pops), "\n")
cat("Fig 3 Panel B (POPS prompt -> utility): n =", nrow(sot_util_pops), "\n")
cat("Supp Fig 6 (utility prompt -> utility): n =", nrow(sot_util_new), "\n")

category_colors_violin <- c(
  "Fungi" = "#9B30D0", "Bacteria" = "#3A8EE6", "Viruses" = "#F4A736",
  "Mycobacteria" = "#D62728", "Parasites" = "#33A02C", "None" = "#EEEEEE"
)
dot_outline_colors <- c(
  "Fungi" = "#9B30D0", "Bacteria" = "#3A8EE6", "Viruses" = "#F4A736",
  "Mycobacteria" = "#D62728", "Parasites" = "#33A02C", "None" = "#333333"
)
category_order <- c("Fungi", "Bacteria", "Viruses", "Mycobacteria", "Parasites", "None")

versa_stats <- list()

make_violin <- function(data, score_col, outcome_col, cat_col,
                        neg_label, pos_label, x_label, panel_label, legend = FALSE,
                        plot_title = panel_label) {
  pos_scores <- data[[score_col]][data[[outcome_col]] == 1]
  neg_scores <- data[[score_col]][data[[outcome_col]] == 0]
  p_val      <- wilcox.test(pos_scores, neg_scores)$p.value
  p_str      <- if (p_val < 0.001) "P < 0.001" else sprintf("P = %.3f", p_val)
  
  roc_obj <- roc(data[[outcome_col]], data[[score_col]], quiet = TRUE, direction = "<")
  auc_val <- as.numeric(auc(roc_obj))
  auc_ci  <- as.numeric(ci.auc(roc_obj, method = "delong"))
  
  versa_stats[[panel_label]] <<- data.frame(
    panel   = panel_label,
    n       = nrow(data),
    n_pos   = sum(data[[outcome_col]] == 1),
    n_neg   = sum(data[[outcome_col]] == 0),
    auc     = auc_val,
    auc_lo  = auc_ci[1],
    auc_hi  = auc_ci[3],
    p_value = p_val
  )
  cat(sprintf("%s: n=%d, AUC=%.3f (95%% CI %.3f\u2013%.3f), p=%.4f\n",
              panel_label, nrow(data), auc_val, auc_ci[1], auc_ci[3], p_val))
  
  plot_data <- data %>%
    mutate(group   = factor(if_else(.data[[outcome_col]] == 1, pos_label, neg_label),
                            levels = c(neg_label, pos_label)),
           dot_cat = factor(.data[[cat_col]], levels = category_order))
  
  ggplot(plot_data, aes(x = group, y = .data[[score_col]])) +
    geom_violin(fill = "#CCCCCC", color = "#AAAAAA", alpha = 0.5, trim = FALSE) +
    geom_jitter(aes(fill = dot_cat, color = dot_cat),
                width = 0.12, size = 2.2, alpha = 0.85, shape = 21, stroke = 0.8) +
    stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 1.5,
                 color = "#333333", fill = NA, linewidth = 0.6) +
    annotate("segment", x = 1, xend = 2, y = 108, yend = 108,
             color = "#333333", linewidth = 0.5) +
    annotate("segment", x = 1, xend = 1, y = 108, yend = 105,
             color = "#333333", linewidth = 0.5) +
    annotate("segment", x = 2, xend = 2, y = 108, yend = 105,
             color = "#333333", linewidth = 0.5) +
    annotate("text", x = 1.5, y = 112, label = p_str,
             fontface = "italic", size = 3.2, color = "#333333") +
    scale_fill_manual(values = category_colors_violin, breaks = category_order,
                      labels = c("Fungi", "Bacteria", "Viruses", "Mycobacteria",
                                 "Parasites", "No POPS diagnosis"),
                      name = "POPS Diagnosis") +
    scale_color_manual(values = dot_outline_colors, breaks = category_order,
                       labels = c("Fungi", "Bacteria", "Viruses", "Mycobacteria",
                                  "Parasites", "No POPS diagnosis"),
                       name = "POPS Diagnosis") +
    scale_y_continuous(limits = c(0, 115), breaks = seq(0, 100, by = 10), expand = c(0, 0)) +
    labs(x = x_label, y = "Median GPT-4o Percentage Assigned", title = plot_title) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title         = element_text(face = "bold", size = 13),
      axis.text.x        = element_text(size = 10, face = "bold"),
      axis.text.y        = element_text(size = 9),
      axis.title         = element_text(size = 10),
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      legend.position    = if (legend) "right" else "none",
      legend.title       = element_text(size = 9, face = "bold"),
      legend.text        = element_text(size = 9),
      plot.margin        = margin(10, 10, 10, 10)
    )
}

# =============================================================================
# FIGURE 3: VERSA SCORE VIOLIN PLOTS
# =============================================================================
set.seed(42)
figure3_panel_a <- make_violin(sot_pops, "pops_median", "pops_outcome", "pops_cat",
                               "No POPS Diagnosis", ">=1 POPS Diagnosis",
                               "Final Microbiological Diagnosis", "A", legend = FALSE)
set.seed(42)
figure3_panel_b <- make_violin(sot_util_pops, "pops_median", "utility_outcome", "utility_cat",
                               "Negative/Neutral", "Positive", "Clinical Impact", "B", legend = TRUE)

legend_plot_fig3  <- cowplot::get_legend(figure3_panel_b)
panel_b_no_legend <- figure3_panel_b + theme(legend.position = "none")

figure3 <- plot_grid(figure3_panel_a, panel_b_no_legend, legend_plot_fig3,
                     ncol = 3, rel_widths = c(1, 1, 0.35), align = "h", axis = "tb")

ggsave("Outputs/Figure3_violin_2panel.pdf", figure3, width = 9, height = 5, units = "in")
ggsave("Outputs/Figure3_violin_2panel.svg", figure3, width = 9, height = 5, units = "in",
       device = svglite::svglite)
cat("Saved: Figure3_violin_2panel\n")

# =============================================================================
# TESTS BELOW THE POPS-PROMPT THRESHOLD (Figure 3B cohort), BY IMPACT GROUP
# "Had mNGS been sent only if the median GPT-4o score was >= 30%..."
# =============================================================================
score_threshold <- 30

threshold_detail <- sot_util_pops %>%
  left_join(test_impact, by = "Patient ID") %>%
  mutate(impact_class = case_when(
    grepl("Positive", groups_present) ~ "Any positive impact",
    grepl("Negative", groups_present) ~ "Any negative impact (no positive)",
    TRUE                              ~ "Neutral only"),
    below_threshold = pops_median < score_threshold)

threshold_summary <- threshold_detail %>%
  group_by(impact_class) %>%
  summarise(Tests = n(),
            `Below threshold (not tested)` = sum(below_threshold),
            `% below threshold` = sprintf("%.1f%%", 100 * mean(below_threshold)),
            .groups = "drop")

threshold_by_combination <- threshold_detail %>%
  filter(below_threshold) %>%
  count(impact_class, groups_present, name = "Tests below threshold")

cat(sprintf("\n=== TESTS BELOW %d%% POPS-PROMPT SCORE (Figure 3B cohort, n=%d) ===\n",
            score_threshold, nrow(threshold_detail)))
print(as.data.frame(threshold_summary), row.names = FALSE, right = FALSE)
cat("\nBelow-threshold tests by exact impact combination:\n")
print(as.data.frame(threshold_by_combination), row.names = FALSE, right = FALSE)

write.csv(threshold_summary, "Outputs/threshold_avoided_by_impact.csv", row.names = FALSE)
write.csv(threshold_detail %>% filter(below_threshold) %>%
            select(`Patient ID`, pops_median, groups_present, impact_class),
          "Outputs/threshold_avoided_tests_list.csv", row.names = FALSE)

# =============================================================================
# FIGURE 4: MORTALITY BY PATHOGEN COUNT (all 145)
# =============================================================================
mortality_data <- sot %>%
  mutate(died = case_when(
    `Survived Index Hospitalization` == "No"  ~ 1,
    `30-day Survival` == "No"                 ~ 1,
    `30-day Survival` == "Yes"                ~ 0,
    `Survived Index Hospitalization` == "Yes" ~ 0,
    TRUE                                      ~ NA_real_
  ))

cat("\n=== MORTALITY SUMMARY ===\n")
cat("Total patients:", nrow(mortality_data), "\n")
cat("Died:", sum(mortality_data$died == 1, na.rm = TRUE),
    "(", round(100 * mean(mortality_data$died == 1, na.rm = TRUE), 1), "%)\n")

# Organism count is the raw `Number of Organisms` column (all organisms
# reported on the mNGS result, agnostic to POPS status), not the genus-
# consolidated count.
count_data <- mortality_data %>%
  select(`Patient ID`, died, `Number of Organisms`) %>%
  filter(!is.na(died)) %>%
  mutate(
    n_pathogens = ifelse(is.na(`Number of Organisms`), 0, `Number of Organisms`),
    pathogen_label = factor(case_when(
      n_pathogens == 0 ~ "0", n_pathogens == 1 ~ "1",
      n_pathogens == 2 ~ "2", n_pathogens >= 3 ~ "3+"
    ), levels = c("0", "1", "2", "3+"))
  )

model_count <- glm(died ~ n_pathogens, data = count_data, family = binomial())
or_count    <- exp(coef(model_count)["n_pathogens"])
ci_count    <- exp(confint.default(model_count)["n_pathogens", ])
p_count     <- summary(model_count)$coefficients["n_pathogens", "Pr(>|z|)"]
p_fmt       <- ifelse(p_count < 0.001, "P < 0.001", paste0("P = ", sprintf("%.3f", p_count)))

count_summary <- count_data %>%
  group_by(pathogen_label) %>%
  summarise(n_patients = n(), n_died = sum(died), mort_rate = mean(died), .groups = "drop")

cat("\n=== MORTALITY BY PATHOGEN COUNT ===\n")
print(count_summary)
cat(sprintf("\nOR per additional pathogen: %.2f (95%% CI %.2f-%.2f), %s\n",
            or_count, ci_count[1], ci_count[2], p_fmt))

grey_fills  <- c("0" = "#CCCCCC", "1" = "#999999", "2" = "#555555", "3+" = "#111111")
annot_label <- sprintf("OR = %.2f (95%% CI %.2f-%.2f) per additional organism\n%s",
                       or_count, ci_count[1], ci_count[2], p_fmt)

figure4 <- ggplot(count_summary, aes(x = pathogen_label, y = mort_rate, fill = pathogen_label)) +
  geom_bar(stat = "identity", width = 0.7, color = "black", linewidth = 0.3) +
  geom_text(aes(label = paste0(n_died, "/", n_patients, "\n", round(mort_rate * 100, 1), "%")),
            vjust = -0.4, size = 3.2, color = "black") +
  annotate("text", x = 3.6, y = max(count_summary$mort_rate) * 1.25,
           label = annot_label, hjust = 1, vjust = 1, size = 3.2,
           fontface = "italic", color = "gray30") +
  scale_fill_manual(values = grey_fills, guide = "none") +
  scale_y_continuous(limits = c(0, max(count_summary$mort_rate) * 1.4),
                     labels = scales::percent) +
  labs(x = "Number of organisms reported", y = "Mortality rate") +
  forest_theme +
  theme(axis.text.x = element_text(size = 10), axis.text.y = element_text(size = 9),
        axis.title = element_text(size = 10), panel.grid.major.x = element_blank())

ggsave("Outputs/Figure4_mortality_pathogen_count.svg", figure4,
       width = 7, height = 7, units = "cm", device = svglite::svglite)
ggsave("Outputs/Figure4_mortality_pathogen_count.pdf", figure4,
       width = 7, height = 7, units = "cm")
cat("Saved: Figure4_mortality_pathogen_count\n")

# =============================================================================
# MORTALITY: ICU-ADJUSTED MODELS (text)
# death ~ organism count + ICU at testing, counting
#   (1) all organisms reported (as in Figure 4)
#   (2) POPS organisms only
# =============================================================================
icu_col <- "In ICU At Testing"

if (icu_col %in% names(sot)) {
  pops_counts <- sot_org %>%
    filter(is_pops_organism) %>%
    count(`Patient ID`, name = "n_pops")
  
  adj_data <- mortality_data %>%
    select(`Patient ID`, died, `Number of Organisms`, icu_raw = all_of(icu_col)) %>%
    filter(!is.na(died)) %>%
    left_join(pops_counts, by = "Patient ID") %>%
    mutate(
      icu    = case_when(tolower(as.character(icu_raw)) %in% c("yes", "1") ~ 1L,
                         tolower(as.character(icu_raw)) %in% c("no", "0", "2") ~ 0L,
                         TRUE ~ NA_integer_),
      n_all  = ifelse(is.na(`Number of Organisms`), 0, `Number of Organisms`),
      n_pops = ifelse(is.na(n_pops), 0, n_pops)
    ) %>%
    filter(!is.na(icu))
  
  icu_adjusted_or <- function(count_col, label) {
    m  <- glm(reformulate(c(count_col, "icu"), "died"), data = adj_data, family = binomial())
    ci <- exp(confint.default(m)[count_col, ])
    tibble(Organisms = label,
           N = nrow(adj_data), Deaths = sum(adj_data$died), `In ICU` = sum(adj_data$icu),
           `ICU-adjusted OR per additional organism (95% CI)` =
             sprintf("%.2f (%.2f-%.2f)", exp(coef(m)[[count_col]]), ci[1], ci[2]),
           P = fmt_pval(summary(m)$coefficients[count_col, "Pr(>|z|)"]))
  }
  
  mortality_icu_adjusted <- bind_rows(
    icu_adjusted_or("n_all",  "All organisms"),
    icu_adjusted_or("n_pops", "POPS organisms only"))
  
  cat("\n=== ICU-ADJUSTED MORTALITY MODELS ===\n")
  print(as.data.frame(mortality_icu_adjusted), row.names = FALSE, right = FALSE)
  write.csv(mortality_icu_adjusted, "Outputs/mortality_icu_adjusted.csv", row.names = FALSE)
} else {
  cat("\nColumn '", icu_col, "' not found; ICU-adjusted mortality models skipped.\n", sep = "")
}

# =============================================================================
# SUPPLEMENTARY FIGURE 1 — built in PowerPoint, not generated here.
# =============================================================================

# =============================================================================
# SUPPLEMENTARY FIGURE 2: SPIRAL DIAGRAM (all 145)
# The 4 impact-uninterpretable patients are plotted but can never receive the
# black "positive impact" ring.
# =============================================================================
org_color_map <- c(
  "Fungi (POPS)" = "#9B30D0", "Bacteria (POPS)" = "#3A8EE6",
  "DNA virus (POPS)" = "#F4A736", "Parasite (POPS)" = "#33A02C",
  "Mycobacteria (POPS)" = "#D62728", "Fungi" = "#AAAAAA",
  "DNA virus" = "#888888", "Bacteria" = "#555555", "Parasite" = "#88BB88"
)
org_order <- c("Fungi (POPS)", "Bacteria (POPS)", "DNA virus (POPS)", "Parasite (POPS)",
               "Mycobacteria (POPS)", "Fungi", "DNA virus", "Bacteria", "Parasite")

plot_data <- sot_dot %>%
  filter(!is.na(Days.From.Transplant)) %>%
  mutate(Days.From.Transplant = as.numeric(Days.From.Transplant)) %>%
  arrange(Days.From.Transplant) %>%
  mutate(
    test_index  = row_number(),
    is_positive = Test.Result == "Positive",
    is_useful   = !is.na(Any.Positive.Impact) & Any.Positive.Impact == "Yes" &
      !Patient.ID %in% uninterpretable_ids,
    is_pops     = !is.na(Positive.Impact.and.or.POPS.Organism) &
      Positive.Impact.and.or.POPS.Organism == "Yes"
  )

cat("\n=== SUPP FIG 2 (spiral) COHORT CHECK ===\n")
cat("Tests plotted:", nrow(plot_data), "\n")
cat("Uninterpretable patients receiving a black ring (must be 0):",
    sum(plot_data$Patient.ID %in% uninterpretable_ids & plot_data$is_useful), "\n")
cat("Total black rings drawn:", sum(plot_data$is_useful), "\n\n")

n_tests  <- nrow(plot_data)
max_days <- max(plot_data$Days.From.Transplant, na.rm = TRUE)

get_organism_types <- function(org_string) {
  if (is.na(org_string) || trimws(org_string) == "") return(character(0))
  types <- trimws(strsplit(org_string, ",")[[1]])
  org_order[org_order %in% types]
}

SVG_W <- 900; SVG_H <- 900
CX <- SVG_W / 2; CY <- SVG_H / 2 + 30
n_turns <- 3.0; theta_max <- n_turns * 2 * pi
r_min <- 30; r_max <- 340
bp1_days <- 90;  bp1_theta <- theta_max * 0.45
bp2_days <- 365; bp2_theta <- theta_max * 0.75

days_to_theta <- function(days) {
  ifelse(days <= bp1_days,
         (days / bp1_days) * bp1_theta,
         ifelse(days <= bp2_days,
                bp1_theta + ((days - bp1_days) / (bp2_days - bp1_days)) * (bp2_theta - bp1_theta),
                bp2_theta + ((days - bp2_days) / (max_days - bp2_days)) * (theta_max - bp2_theta)))
}

theta_to_xy <- function(theta, r) {
  phi <- pi / 2 - theta
  c(CX + r * cos(phi), CY - r * sin(phi))
}

spiral_r <- function(theta) r_min + (r_max - r_min) * (theta / theta_max)

svg_lines <- c()
add <- function(...) { svg_lines <<- c(svg_lines, paste0(...)) }

pie_slice_path <- function(cx, cy, r, start_angle, end_angle, fill_color,
                           stroke_color = "none", stroke_width = 0) {
  if (abs(end_angle - start_angle) >= 2 * pi - 0.001) {
    return(sprintf(
      '<circle cx="%.2f" cy="%.2f" r="%.2f" fill="%s" stroke="%s" stroke-width="%.1f"/>',
      cx, cy, r, fill_color, stroke_color, stroke_width))
  }
  x1 <- cx + r * cos(start_angle); y1 <- cy - r * sin(start_angle)
  x2 <- cx + r * cos(end_angle);   y2 <- cy - r * sin(end_angle)
  large_arc <- ifelse(abs(end_angle - start_angle) > pi, 1, 0)
  sprintf(
    '<path d="M %.2f %.2f L %.2f %.2f A %.2f %.2f 0 %d 0 %.2f %.2f Z" fill="%s" stroke="%s" stroke-width="%.1f"/>',
    cx, cy, x1, y1, r, r, large_arc, x2, y2, fill_color, stroke_color, stroke_width)
}

theta_seq     <- seq(0, theta_max, length.out = 1000)
spiral_points <- sapply(theta_seq, function(th) {
  xy <- theta_to_xy(th, spiral_r(th))
  sprintf("%.2f,%.2f", xy[1], xy[2])
})

add('<?xml version="1.0" encoding="UTF-8"?>')
add(sprintf('<svg width="%d" height="%d" xmlns="http://www.w3.org/2000/svg">', SVG_W, SVG_H + 160))
add('<rect width="100%" height="100%" fill="white"/>')
add(sprintf('<text x="%d" y="28" text-anchor="middle" font-family="Helvetica, Arial, sans-serif"', SVG_W %/% 2))
add('  font-size="16" font-weight="bold" fill="#222222">mNGS Tests by Days Post-Transplant</text>')
add(sprintf('<polyline points="%s"', paste(spiral_points, collapse = " ")))
add('  fill="none" stroke="#CCCCCC" stroke-width="1.5"/>')

tick_days <- unique(c(seq(0, 90, by = 14), seq(90, 365, by = 30), seq(730, 5000, by = 365)))
tick_days <- tick_days[tick_days <= max_days]
for (td in tick_days) {
  th <- days_to_theta(td); r <- spiral_r(th); phi <- pi / 2 - th
  add(sprintf('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#999999" stroke-width="1"/>',
              CX + (r - 8) * cos(phi), CY - (r - 8) * sin(phi),
              CX + (r + 8) * cos(phi), CY - (r + 8) * sin(phi)))
  yr_label <- if (td == 0) "0" else if (td <= 90) paste0(round(td / 7), "w") else
    if (td < 365) paste0(round(td / 30.4), "m") else paste0(round(td / 365), "y")
  add(sprintf('<text x="%.2f" y="%.2f" text-anchor="middle" dominant-baseline="middle" font-family="Helvetica, Arial, sans-serif" font-size="9" fill="#666666">%s</text>',
              CX + (r + 20) * cos(phi), CY - (r + 20) * sin(phi), yr_label))
}

circle_r <- 7; feather_len <- 16; feather_len_imp <- 36
for (i in 1:n_tests) {
  row <- plot_data[i, ]
  th  <- days_to_theta(row$Days.From.Transplant)
  phi <- pi / 2 - th
  r_spiral <- spiral_r(th)
  x_base <- CX + r_spiral * cos(phi); y_base <- CY - r_spiral * sin(phi)
  
  is_highlighted <- !is.na(row$Positive.Impact.and.or.POPS.Organism) &&
    row$Positive.Impact.and.or.POPS.Organism == "Yes"
  f_len    <- ifelse(is_highlighted, feather_len_imp, feather_len)
  f_stroke <- ifelse(is_highlighted, "#999999", "#DDDDDD")
  f_width  <- ifelse(is_highlighted, 1.0, 0.6)
  x_tip <- x_base + f_len * cos(phi); y_tip <- y_base - f_len * sin(phi)
  add(sprintf('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="%.1f"/>',
              x_base, y_base, x_tip, y_tip, f_stroke, f_width))
  
  org_types <- get_organism_types(row$Organism.Types)
  n_slices  <- length(org_types)
  if (n_slices == 0) {
    add(sprintf('<circle cx="%.2f" cy="%.2f" r="%.2f" fill="white" stroke="#CCCCCC" stroke-width="1"/>',
                x_tip, y_tip, circle_r))
  } else if (n_slices == 1) {
    add(sprintf('<circle cx="%.2f" cy="%.2f" r="%.2f" fill="%s" stroke="none"/>',
                x_tip, y_tip, circle_r, org_color_map[[org_types[1]]]))
  } else {
    slice_angle <- 2 * pi / n_slices
    for (s in seq_along(org_types)) {
      add(pie_slice_path(x_tip, y_tip, circle_r,
                         pi / 2 - s * slice_angle, pi / 2 - (s - 1) * slice_angle,
                         org_color_map[[org_types[s]]]))
    }
  }
  if (!is.na(row$is_useful) && row$is_useful) {
    add(sprintf('<circle cx="%.2f" cy="%.2f" r="%.2f" fill="none" stroke="black" stroke-width="1.8"/>',
                x_tip, y_tip, circle_r))
  }
}

leg_x <- 30; leg_y <- SVG_H + 20; leg_r <- 7; leg_gap <- 22; leg_col2 <- SVG_W / 2 + 20
add(sprintf('<text x="%d" y="%d" font-family="Helvetica, Arial, sans-serif" font-size="11" font-weight="bold" fill="#222222">Legend</text>',
            leg_x, leg_y))
legend_items <- list(
  list(col = "#9B30D0", label = "Fungi (POPS)"),
  list(col = "#3A8EE6", label = "Bacteria (POPS)"),
  list(col = "#F4A736", label = "DNA virus (POPS)"),
  list(col = "#D62728", label = "Mycobacteria (POPS)"),
  list(col = "#33A02C", label = "Parasite (POPS)"),
  list(col = "#AAAAAA", label = "Other fungus"),
  list(col = "#888888", label = "Other DNA virus"),
  list(col = "#555555", label = "Other bacteria"),
  list(col = "white",   label = "Negative test", stroke = "#CCCCCC"),
  list(col = "#AAAAAA", label = "Positive impact (black ring)", ring = TRUE)
)
for (j in seq_along(legend_items)) {
  item <- legend_items[[j]]
  lx <- if (j <= 5) leg_x else leg_col2
  ly <- leg_y + 15 + ((if (j <= 5) j else j - 5) - 1) * leg_gap
  stroke_col <- if (!is.null(item$stroke)) item$stroke else "none"
  add(sprintf('<circle cx="%d" cy="%.1f" r="%d" fill="%s" stroke="%s" stroke-width="1"/>',
              lx + leg_r, ly + 0.5, leg_r, item$col, stroke_col))
  if (!is.null(item$ring) && item$ring) {
    add(sprintf('<circle cx="%d" cy="%.1f" r="%d" fill="none" stroke="black" stroke-width="1.8"/>',
                lx + leg_r, ly + 0.5, leg_r))
  }
  add(sprintf('<text x="%d" y="%.1f" font-family="Helvetica, Arial, sans-serif" font-size="10" fill="#333333" dominant-baseline="middle">%s</text>',
              lx + leg_r * 2 + 5, ly + 0.5, item$label))
}
add(sprintf('<text x="%d" y="%.1f" font-family="Helvetica, Arial, sans-serif" font-size="9" fill="#666666">%s</text>',
            leg_x, leg_y + 15 + 5 * leg_gap + 6,
            paste0("All ", n_tests, " tests shown. Clinical impact could not be assessed for ",
                   length(uninterpretable_ids), " patients; these are plotted without a black ring.")))
add('</svg>')

writeLines(paste(svg_lines, collapse = "\n"), "Outputs/SuppFig2_spiral.svg")
cat("Saved: SuppFig2_spiral.svg\n")

org_name_cols <- paste0("Organism.", 1:10)
annotation_table <- plot_data %>%
  filter(Positive.Impact.and.or.POPS.Organism == "Yes") %>%
  arrange(Days.From.Transplant) %>%
  mutate(
    organism_names = apply(select(., all_of(org_name_cols)), 1, function(row) {
      vals <- trimws(row[!is.na(row) & trimws(row) != ""])
      if (length(vals) == 0) "Negative test" else paste(vals, collapse = "; ")
    }),
    impact_assessable = !Patient.ID %in% uninterpretable_ids
  ) %>%
  select(Patient.ID, Days.From.Transplant, Organs.Transplanted,
         organism_names, Organism.Types, Any.Positive.Impact,
         Positive.Impact.and.or.POPS.Organism, impact_assessable)
write.csv(annotation_table, "Outputs/SuppFig2_spiral_annotations.csv", row.names = FALSE)

# =============================================================================
# SUPPLEMENTARY FIGURE 3 — impact flow diagram, built in PowerPoint from the
# IMPACT SUMMARY section above.
# =============================================================================

# =============================================================================
# SUPPLEMENTARY FIGURE 4: ALLUVIAL / SANKEY (n=141)
# =============================================================================
pops_category_order <- c("POPS Fungi", "POPS Bacteria", "POPS DNA virus",
                         "POPS Mycobacteria", "POPS Parasites")
ops_category_order  <- c("Other Fungi", "Other Bacteria", "Other DNA virus", "Negative test")

pops_colors <- c(
  "POPS Fungi" = "#9B30D0", "POPS Bacteria" = "#3A8EE6", "POPS DNA virus" = "#F4A736",
  "POPS Mycobacteria" = "#D62728", "POPS Parasites" = "#33A02C"
)
ops_colors <- c(
  "Other Fungi" = "#D4AAEE", "Other Bacteria" = "#A8CDEF",
  "Other DNA virus" = "#FAD68B", "Negative test" = "#CCCCCC"
)

impact_node_order_filtered <- c(
  "Positive Impact: Change in therapy by mNGS results [include immunosuppression]",
  "Positive Impact: Procedure done as a result of testing",
  "Positive Impact: Procedure avoided as a result of testing",
  "Positive Impact: mNGS resulted in hospital infection prevention intervention",
  "Neutral Impact, result reflected known diagnosis by conventional microbiological testing",
  "Neutral Impact: Result showed new organism deemed clinically irrelevant (colonizer, translocation, unrelated to clinical syndrome); no change in management",
  "Negative Impact, Unnecessary diagnostic investigations or invasive procedures",
  "Negative Impact, Unnecessary Treatment",
  "Neutral impact: negative result; no change in diagnosis or management"
)

impact_colors <- c(
  "Positive Impact: Change in therapy by mNGS results [include immunosuppression]"                                                                            = "#1a7a1a",
  "Positive Impact: Procedure done as a result of testing"                                                                                                     = "#2ea02e",
  "Positive Impact: Procedure avoided as a result of testing"                                                                                                  = "#5bbf5b",
  "Positive Impact: mNGS resulted in hospital infection prevention intervention"                                                                               = "#8fd88f",
  "Neutral Impact, result reflected known diagnosis by conventional microbiological testing"                                                                    = "#999999",
  "Neutral Impact: Result showed new organism deemed clinically irrelevant (colonizer, translocation, unrelated to clinical syndrome); no change in management" = "#bbbbbb",
  "Negative Impact, Unnecessary diagnostic investigations or invasive procedures"                                                                               = "#f0f0f0",
  "Negative Impact, Unnecessary Treatment"                                                                                                                      = "#f8f8f8",
  "Neutral impact: negative result; no change in diagnosis or management"                                                                                       = "#ffffff"
)

map_impact <- function(x) {
  case_when(
    grepl("Change in therapy",                     x, ignore.case = TRUE) ~ impact_node_order_filtered[1],
    grepl("Procedure done",                        x, ignore.case = TRUE) ~ impact_node_order_filtered[2],
    grepl("Procedure avoided",                     x, ignore.case = TRUE) ~ impact_node_order_filtered[3],
    grepl("infection prevention intervention",     x, ignore.case = TRUE) ~ impact_node_order_filtered[4],
    grepl("known diagnosis",                       x, ignore.case = TRUE) ~ impact_node_order_filtered[5],
    grepl("clinically irrelevant",                 x, ignore.case = TRUE) ~ impact_node_order_filtered[6],
    grepl("Unnecessary diagnostic investigations", x, ignore.case = TRUE) ~ impact_node_order_filtered[7],
    grepl("Unnecessary Treatment",                 x, ignore.case = TRUE) ~ impact_node_order_filtered[8],
    grepl("Unable to assess",                      x, ignore.case = TRUE) ~ "Unable to assess",
    grepl("negative result",                       x, ignore.case = TRUE) ~ impact_node_order_filtered[9],
    TRUE                                                                   ~ paste0("UNMATCHED: ", x)
  )
}

sankey_edges_long <- sot_org_141 %>%
  mutate(impact_list = strsplit(
    impact,
    ";\\s*(?=Positive Impact|Neutral Impact|Negative Impact|Unable to assess)",
    perl = TRUE)) %>%
  unnest(impact_list) %>%
  filter(!is.na(impact_list) & trimws(impact_list) != "") %>%
  mutate(impact_clean = map_impact(impact_list))

sankey_edges <- sankey_edges_long %>%
  filter(impact_clean != "Unable to assess") %>%
  count(category = category_detail, impact = impact_clean, name = "freq")

neg_test_edges <- sot_141 %>%
  filter(`Test Result` == "Negative") %>%
  count(category = "Negative test", impact = `Negative Test Impact`, name = "freq")

sankey_edges_filtered <- bind_rows(sankey_edges, neg_test_edges) %>%
  mutate(impact = factor(as.character(impact), levels = impact_node_order_filtered)) %>%
  filter(!is.na(impact))

cat("\n=== Filtered sankey_edges ===\n")
print(sankey_edges_filtered, n = Inf)

build_sankey_ggplot <- function(edge_data, cat_order, cat_colors, title, base_filename) {
  edge_data <- edge_data %>%
    filter(as.character(category) %in% cat_order, freq > 0) %>%
    mutate(category = factor(as.character(category), levels = cat_order),
           impact   = factor(as.character(impact),   levels = impact_node_order_filtered)) %>%
    filter(!is.na(category), !is.na(impact))
  if (nrow(edge_data) == 0) { cat("No edges for:", title, "\n"); return(invisible(NULL)) }
  
  p <- ggplot(edge_data, aes(axis1 = category, axis2 = impact, y = freq)) +
    geom_alluvium(aes(fill = category), alpha = 0.7, width = 1/4, knot.pos = 0.4) +
    geom_stratum(aes(fill = after_stat(stratum)), width = 1/4,
                 color = "grey40", linewidth = 0.3) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)),
              size = 3.0, fontface = "bold", color = "black") +
    scale_fill_manual(values = c(cat_colors, impact_colors), na.value = "#eeeeee", guide = "none") +
    scale_x_discrete(limits = c("Organism Group", "Clinical Impact"),
                     expand = expansion(mult = c(0.05, 0.05))) +
    labs(title = title, y = "Number of organism-impact flows",
         caption = "Note: organisms with multiple impacts contribute one flow per impact") +
    theme_minimal(base_size = 12) +
    theme(
      plot.title       = element_text(hjust = 0.5, face = "bold", size = 13),
      plot.caption     = element_text(size = 8, color = "gray50", hjust = 0.5),
      axis.text.x      = element_text(face = "bold", size = 11),
      axis.text.y      = element_text(size = 9),
      axis.title.y     = element_text(size = 10),
      panel.grid       = element_blank(),
      plot.background  = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      plot.margin      = margin(15, 80, 15, 20)
    )
  
  fig_h <- max(7, (length(unique(as.character(edge_data$category))) +
                     length(unique(as.character(edge_data$impact)))) * 0.55 + 2)
  ggsave(paste0(base_filename, ".svg"), p, width = 12, height = fig_h, units = "in",
         device = svglite::svglite, bg = "white")
  cat("Saved:", paste0(base_filename, ".svg\n"))
  p
}

pops_sankey <- build_sankey_ggplot(sankey_edges_filtered, pops_category_order, pops_colors,
                                   "POPS Organisms \u2192 Clinical Impact",
                                   "Outputs/SuppFig4a_sankey_POPS")
ops_sankey  <- build_sankey_ggplot(sankey_edges_filtered, ops_category_order, ops_colors,
                                   "Non-POPS Organisms \u2192 Clinical Impact",
                                   "Outputs/SuppFig4b_sankey_nonPOPS")

# =============================================================================
# SUPPLEMENTARY FIGURE 5 — generated above, after Figure 2.
# =============================================================================

# =============================================================================
# SUPPLEMENTARY FIGURE 6: Utility prompt -> utility outcome
# =============================================================================
set.seed(42)
supp_panel_fig6 <- make_violin(sot_util_new, "util_median", "utility_outcome", "utility_cat",
                               "Negative/Neutral", "Positive", "Clinical Impact", "SuppFig6",
                               legend = TRUE, plot_title = NULL)
supp_fig6 <- plot_grid(supp_panel_fig6 + theme(legend.position = "none"),
                       cowplot::get_legend(supp_panel_fig6),
                       ncol = 2, rel_widths = c(1, 0.35), align = "h", axis = "tb")
ggsave("Outputs/SuppFig6_utility_prompt.pdf", supp_fig6, width = 5.5, height = 5, units = "in")
ggsave("Outputs/SuppFig6_utility_prompt.svg", supp_fig6, width = 5.5, height = 5, units = "in",
       device = svglite::svglite)

write.csv(do.call(rbind, versa_stats), "Outputs/versa_auc_stats.csv", row.names = FALSE)

# =============================================================================
# SUPPLEMENTARY FIGURE 7: MORTALITY BY ORGANISM / CATEGORY (all 145)
# =============================================================================
mortality_unique <- sot_org %>%
  left_join(mortality_data %>% select(`Patient ID`, died), by = "Patient ID") %>%
  filter(!is.na(died))

calculate_or_mortality <- function(gn, organism_data, mortality_df) {
  patients_with_org <- organism_data %>% filter(genus == gn) %>% pull(`Patient ID`) %>% unique()
  d <- mortality_df %>% filter(!is.na(died)) %>%
    mutate(has_org = as.integer(`Patient ID` %in% patients_with_org))
  n_total <- sum(d$has_org); n_died <- sum(d$has_org == 1 & d$died == 1)
  tryCatch({
    ct <- table(d$has_org, d$died)
    if (nrow(ct) < 2 | ncol(ct) < 2)
      return(tibble(OR = NA, lower_CI = NA, upper_CI = NA, p_value = NA,
                    n_patients = n_total, n_died = n_died))
    ft <- fisher.test(ct)
    tibble(OR = ft$estimate, lower_CI = ft$conf.int[1], upper_CI = ft$conf.int[2],
           p_value = ft$p.value, n_patients = n_total, n_died = n_died)
  }, error = function(e) tibble(OR = NA, lower_CI = NA, upper_CI = NA, p_value = NA,
                                n_patients = n_total, n_died = n_died))
}

organism_counts <- mortality_unique %>% count(genus) %>% filter(n >= 3) %>% pull(genus)

mortality_results_raw <- tibble(genus = organism_counts) %>%
  rowwise() %>%
  mutate(stats    = list(calculate_or_mortality(genus, mortality_unique, mortality_data)),
         label    = display_name(genus),
         category = get_type(genus)) %>%
  unnest(stats) %>%
  ungroup() %>%
  rename(p_value_raw = p_value)

mortality_results <- mortality_results_raw %>%
  mutate(
    p_value_adj = p.adjust(p_value_raw, method = "BH"),
    p_label = case_when(
      p_value_adj < 0.001 ~ "P<0.001",
      p_value_adj < 0.01  ~ paste0("P=", sprintf("%.3f", p_value_adj)),
      p_value_adj < 0.05   ~ paste0("P=", sprintf("%.2f",  p_value_adj)),
      TRUE                ~ ""),
    OR_display       = case_when(is.infinite(OR) & OR > 0 ~ 60, OR < 0.1 | OR == 0 ~ 0.1, TRUE ~ OR),
    OR_lower_display = case_when(is.infinite(lower_CI) | lower_CI < 0.1 ~ 0.1, TRUE ~ lower_CI),
    OR_upper_display = case_when(is.infinite(upper_CI) | upper_CI > 60 ~ 60, TRUE ~ upper_CI),
    fill_color       = ifelse(p_value_adj < 0.05, as.character(category), "white")
  ) %>%
  arrange(OR_display) %>%
  mutate(label = factor(label, levels = label))

n_organisms_mort <- nrow(mortality_results)

supp7_panel_a <- ggplot(mortality_results, aes(y = label, x = OR_display, color = category)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.8) +
  geom_errorbarh(aes(xmin = OR_lower_display, xmax = OR_upper_display),
                 height = 0.2, linewidth = 0.4, alpha = 0.5) +
  geom_point(aes(size = n_patients, fill = fill_color), shape = 21, stroke = 1.5) +
  geom_text(aes(x = OR_upper_display, label = p_label),
            hjust = -0.15, size = 2.8, fontface = "italic") +
  annotate("segment", x = 0.55, xend = 0.15,
           y = n_organisms_mort + 1.5, yend = n_organisms_mort + 1.5,
           arrow = arrow(length = unit(0.3, "cm"), type = "closed"),
           color = "gray30", linewidth = 1) +
  annotate("text", x = 0.3, y = n_organisms_mort + 2.2, label = "Lower mortality",
           hjust = 0.5, size = 3, fontface = "bold", color = "gray30") +
  annotate("segment", x = 1.8, xend = 6,
           y = n_organisms_mort + 1.5, yend = n_organisms_mort + 1.5,
           arrow = arrow(length = unit(0.3, "cm"), type = "closed"),
           color = "gray30", linewidth = 1) +
  annotate("text", x = 3.5, y = n_organisms_mort + 2.2, label = "Higher mortality",
           hjust = 0.5, size = 3, fontface = "bold", color = "gray30") +
  scale_color_manual(values = category_colors) +
  scale_fill_manual(values = c(category_colors, "white" = "white"), guide = "none") +
  scale_size_continuous(range = c(3, 14)) +
  scale_x_continuous(trans = "log10",
                     breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 60),
                     labels = c("0.1", "0.2", "0.5", "1", "2", "5", "10", "20", ">20"),
                     limits = c(0.1, 60)) +
  coord_cartesian(ylim = c(0.5, n_organisms_mort + 3), clip = "off") +
  labs(x = "Odds Ratio (log scale)", y = "", title = "A") +
  forest_theme +
  theme(plot.margin = margin(5, 60, 5, 5), plot.title = element_text(face = "bold", size = 12))

mortality_patient_level <- mortality_data %>%
  select(`Patient ID`, died) %>%
  filter(!is.na(died)) %>%
  left_join(mortality_unique %>%
              group_by(`Patient ID`) %>%
              summarise(has_pops_organism = any(is_pops_organism), .groups = "drop"),
            by = "Patient ID") %>%
  mutate(has_pops_organism = replace_na(has_pops_organism, FALSE))

fisher_mort <- fisher.test(table("Died" = mortality_patient_level$died,
                                 "POPS" = mortality_patient_level$has_pops_organism))
p_text_mort <- ifelse(fisher_mort$p.value < 0.001, "P < 0.001",
                      paste0("P = ", sprintf("%.3f", fisher_mort$p.value)))

plot_mort_2x2 <- mortality_patient_level %>%
  mutate(died_label = ifelse(died == 1, "Yes", "No"),
         pops_label = ifelse(has_pops_organism, "Yes", "No")) %>%
  count(died_label, pops_label) %>%
  group_by(pops_label) %>%
  mutate(total = sum(n), pct = round(n / total * 100, 1),
         label = paste0(n, "\n(", pct, "%)")) %>%
  ungroup()

supp7_panel_b <- ggplot(plot_mort_2x2, aes(x = died_label, y = pops_label, fill = pct)) +
  geom_tile(color = "white", linewidth = 2) +
  geom_text(aes(label = label), size = 4, fontface = "bold") +
  annotate("text", x = 1.5, y = 2.6, label = p_text_mort,
           size = 3.5, fontface = "italic", color = "gray30", hjust = 0.5) +
  scale_fill_gradient(low = "#d1e5f0", high = "#08519c", guide = "none") +
  scale_x_discrete(limits = c("No", "Yes"), labels = c("No" = "Survived", "Yes" = "Died")) +
  labs(x = "", y = "POPS Organism Identified", title = "B") +
  theme_minimal() +
  theme(axis.text = element_text(size = 9), axis.title = element_text(size = 9),
        legend.position = "none", panel.grid = element_blank(),
        plot.margin = margin(15, 10, 5, 10), aspect.ratio = 1) +
  coord_cartesian(clip = "off")

mortality_unique_detail <- mortality_unique %>%
  filter(!category_detail %in% c("POPS Parasites", "ssRNA virus"))

calc_or_mortality_detail <- function(cat_name, organism_data, mortality_df) {
  patients_with_cat <- organism_data %>% filter(category_detail == cat_name) %>%
    pull(`Patient ID`) %>% unique()
  d <- mortality_df %>% filter(!is.na(died)) %>%
    mutate(has_cat = as.integer(`Patient ID` %in% patients_with_cat))
  n_total <- sum(d$has_cat); n_died <- sum(d$has_cat == 1 & d$died == 1)
  tryCatch({
    ct <- table(d$has_cat, d$died)
    if (nrow(ct) < 2 | ncol(ct) < 2)
      return(tibble(OR = NA, lower_CI = NA, upper_CI = NA, p_value = NA,
                    n_patients = n_total, n_died = n_died))
    ft <- fisher.test(ct)
    tibble(OR = ft$estimate, lower_CI = ft$conf.int[1], upper_CI = ft$conf.int[2],
           p_value = ft$p.value, n_patients = n_total, n_died = n_died)
  }, error = function(e) tibble(OR = NA, lower_CI = NA, upper_CI = NA, p_value = NA,
                                n_patients = n_total, n_died = n_died))
}

detail_categories <- mortality_unique_detail %>% count(category_detail) %>%
  filter(n >= 3) %>% pull(category_detail)

detail_mortality_results_raw <- tibble(category_detail = detail_categories) %>%
  rowwise() %>%
  mutate(stats = list(calc_or_mortality_detail(category_detail, mortality_unique_detail,
                                               mortality_data))) %>%
  unnest(stats) %>%
  ungroup() %>%
  rename(p_value_raw = p_value)

detail_mortality_results <- detail_mortality_results_raw %>%
  mutate(
    p_value_adj = p.adjust(p_value_raw, method = "BH"),
    p_label = case_when(
      p_value_adj < 0.001 ~ "P<0.001",
      p_value_adj < 0.01  ~ paste0("P=", sprintf("%.3f", p_value_adj)),
      p_value_adj < 0.05  ~ paste0("P=", sprintf("%.2f", p_value_adj)),
      TRUE                ~ ""),
    OR_display       = case_when(is.infinite(OR) & OR > 0 ~ 20, OR < 0.1 | OR == 0 ~ 0.1, TRUE ~ OR),
    OR_lower_display = case_when(is.infinite(lower_CI) | lower_CI < 0.1 ~ 0.1, TRUE ~ lower_CI),
    OR_upper_display = case_when(is.infinite(upper_CI) | upper_CI > 20 ~ 20, TRUE ~ upper_CI),
    fill_color       = ifelse(p_value_adj < 0.05,
                              category_detail_colors[as.character(category_detail)], "white")
  ) %>%
  arrange(OR_display) %>%
  mutate(category_detail = factor(category_detail, levels = category_detail))

n_cat_detail <- nrow(detail_mortality_results)

supp7_panel_c <- ggplot(detail_mortality_results, aes(y = category_detail, x = OR_display)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.8) +
  geom_errorbarh(aes(xmin = OR_lower_display, xmax = OR_upper_display, color = category_detail),
                 height = 0.15, linewidth = 0.8, alpha = 0.7) +
  geom_point(aes(size = n_patients, fill = fill_color, color = category_detail),
             shape = 21, stroke = 1.5) +
  scale_fill_identity() +
  scale_color_manual(values = category_detail_colors, guide = "none") +
  geom_text(aes(x = OR_upper_display, label = p_label),
            hjust = -0.15, size = 2.8, fontface = "italic") +
  annotate("segment", x = 0.55, xend = 0.15, y = n_cat_detail + 1.2, yend = n_cat_detail + 1.2,
           arrow = arrow(length = unit(0.25, "cm"), type = "closed"),
           color = "gray30", linewidth = 0.8) +
  annotate("text", x = 0.3, y = n_cat_detail + 1.8, label = "Lower mortality",
           hjust = 0.5, size = 2.8, fontface = "bold", color = "gray30") +
  annotate("segment", x = 1.8, xend = 6, y = n_cat_detail + 1.2, yend = n_cat_detail + 1.2,
           arrow = arrow(length = unit(0.25, "cm"), type = "closed"),
           color = "gray30", linewidth = 0.8) +
  annotate("text", x = 3.5, y = n_cat_detail + 1.8, label = "Higher mortality",
           hjust = 0.5, size = 2.8, fontface = "bold", color = "gray30") +
  scale_size_continuous(range = c(3, 12)) +
  scale_x_continuous(trans = "log10",
                     breaks = c(0.1, 0.5, 1, 2, 5, 10, 20),
                     labels = c("0.1", "0.5", "1", "2", "5", "10", ">10"),
                     limits = c(0.08, 35)) +
  coord_cartesian(ylim = c(0.5, n_cat_detail + 2.5), clip = "off") +
  labs(x = "Odds Ratio (log scale)", y = "", title = "C") +
  forest_theme +
  theme(axis.text.y = element_text(size = 9, face = "bold"),
        plot.margin = margin(5, 35, 5, 5),
        plot.title  = element_text(face = "bold", size = 12))

right_column <- plot_grid(supp7_panel_b + theme(plot.margin = margin(5, 5, 2, 5)),
                          supp7_panel_c + theme(plot.margin = margin(2, 35, 5, 5)),
                          ncol = 1, align = "v", axis = "lr", rel_heights = c(0.6, 0.4))

supp_fig7 <- plot_grid(supp7_panel_a, right_column, ncol = 2,
                       align = "h", axis = "tb", rel_widths = c(1.5, 1))

ggsave("Outputs/SuppFig7_mortality_organism_category.svg", supp_fig7,
       width = 32, height = 18, units = "cm", device = svglite::svglite)
ggsave("Outputs/SuppFig7_mortality_organism_category.pdf", supp_fig7,
       width = 32, height = 18, units = "cm")
cat("Saved: SuppFig7_mortality_organism_category\n")

# =============================================================================
# TABLE 1 — organism impact assessment scale, not generated here.
# SUPPLEMENTARY TABLE 1 — CMT by test indication, generated by
# cmt_by_syndrome.R.
# =============================================================================

# =============================================================================
# SUPPLEMENTARY TABLES 2 & 3: Sensitivity / specificity (all 145)
# =============================================================================
SENSSPEC_UNIT          <- "patient"
INCLUDE_DETECTION_ONLY <- TRUE   # keep genera mNGS reported but no patient was diagnosed with

dx_long_ss <- bind_rows(lapply(1:5, function(i) {
  sot %>%
    select(pid = `Patient ID`,
           dx  = all_of(paste0("Diagnosis ", i)),
           mth = all_of(paste0("Diagnosis ", i, " Method"))) %>%
    mutate(dx = as.character(dx), mth = as.character(mth)) %>%
    filter(!is.na(dx), trimws(dx) != "", dx != "nan") %>%
    filter(!grepl("st\\.?\\s*louis", dx, ignore.case = TRUE))
})) %>%
  mutate(
    genus  = as_genus(dx),
    cat    = as_category(genus),
    method = case_when(
      grepl("mNGS only",               mth, ignore.case = TRUE) ~ "mNGS only",
      grepl("mNGS first|simultaneous", mth, ignore.case = TRUE) ~ "mNGS first or simultaneous",
      grepl("CMT first",               mth, ignore.case = TRUE) ~ "CMT first",
      grepl("CMT only",                mth, ignore.case = TRUE) ~ "CMT only",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(method))

det_long_ss <- bind_rows(lapply(1:10, function(i) {
  sot %>%
    select(pid = `Patient ID`, org = all_of(paste0("Organism ", i))) %>%
    mutate(org = as.character(org)) %>%
    filter(!is.na(org), trimws(org) != "", org != "nan")
})) %>%
  mutate(genus = as_genus(org), cat = as_category(genus))

compute_metrics <- function(label, genera_set, unit = c("patient", "organism")) {
  unit <- match.arg(unit)
  
  dxb <- dx_long_ss %>% filter(genus %in% genera_set) %>%
    group_by(pid) %>% summarise(g = list(unique(genus)), .groups = "drop")
  detb <- det_long_ss %>% filter(genus %in% genera_set) %>%
    group_by(pid) %>% summarise(g = list(unique(genus)), .groups = "drop")
  
  dx_pids  <- dxb$pid
  det_pids <- detb$pid
  gset <- function(tbl, p) if (p %in% tbl$pid) tbl$g[tbl$pid == p][[1]] else character(0)
  
  if (unit == "patient") {
    both    <- intersect(dx_pids, det_pids)
    tp_pids <- both[vapply(both,
                           function(p) length(intersect(gset(dxb, p), gset(detb, p))) > 0,
                           logical(1))]
    TP    <- length(tp_pids)
    FN    <- length(setdiff(dx_pids, tp_pids))
    FP    <- length(setdiff(det_pids, dx_pids))
    denom <- length(all_pids)
    TN    <- denom - TP - FN - FP
  } else {
    TP <- 0; FP <- 0; FN <- 0
    for (gg in genera_set) {
      d <- unique(dx_long_ss$pid[dx_long_ss$genus   == gg])
      e <- unique(det_long_ss$pid[det_long_ss$genus == gg])
      TP <- TP + length(intersect(d, e))
      FN <- FN + length(setdiff(d, e))
      FP <- FP + length(setdiff(e, d))
    }
    denom <- length(all_pids) * length(genera_set)
    TN    <- denom - TP - FN - FP
  }
  
  stopifnot(`2x2 does not sum to the denominator` = (TP + FP + FN + TN == denom))
  
  pct <- function(a, b) if ((a + b) > 0) sprintf("%.1f%%", 100 * a / (a + b)) else "\u2014"
  
  data.frame(
    Category          = label,
    `N final dx`      = length(dx_pids),
    `N mNGS detected` = length(det_pids),
    TP = TP, FP = FP, FN = FN, TN = TN,
    Sensitivity = pct(TP, FN), Specificity = pct(TN, FP),
    PPV = pct(TP, FP), NPV = pct(TN, FN),
    check.names = FALSE
  )
}

all_genera <- sort(union(unique(dx_long_ss$genus), unique(det_long_ss$genus)))

supp_table3 <- bind_rows(lapply(all_genera, function(g) compute_metrics(g, g))) %>%
  mutate(Organism            = as_label(Category),
         `Organism category` = as_category(Category))

if (!INCLUDE_DETECTION_ONLY) supp_table3 <- supp_table3 %>% filter(`N final dx` > 0)

supp_table3 <- supp_table3 %>%
  arrange(`Organism category`, desc(`N final dx`), desc(`N mNGS detected`)) %>%
  select(Organism, `Organism category`, `N final dx`, `N mNGS detected`,
         TP, FP, FN, TN, Sensitivity, Specificity, PPV, NPV)

cat("\n=== SUPPLEMENTARY TABLE 3: Per-pathogen sens/spec ===\n")
print(supp_table3, row.names = FALSE)
write.csv(supp_table3, "Outputs/SuppTable3_pathogen_sensspec.csv", row.names = FALSE)

category_levels <- c("POPS Bacteria", "POPS Fungi", "POPS DNA virus",
                     "POPS Mycobacteria", "POPS Parasites",
                     "Other Bacteria", "Other Fungi", "Other DNA virus", "ssRNA virus")

genera_by_cat <- lapply(category_levels, function(cc) all_genera[as_category(all_genera) == cc])
names(genera_by_cat) <- category_levels

supp_table2 <- bind_rows(lapply(category_levels, function(cc) {
  gs <- genera_by_cat[[cc]]
  if (length(gs) == 0) return(NULL)
  compute_metrics(cc, gs, unit = SENSSPEC_UNIT)
}))

cat("\n=== SUPPLEMENTARY TABLE 2: Per-category sens/spec (unit =", SENSSPEC_UNIT, ") ===\n")
print(supp_table2, row.names = FALSE)
write.csv(supp_table2, "Outputs/SuppTable2_category_sensspec.csv", row.names = FALSE)

# =============================================================================
# SUPPLEMENTARY TABLE 4: POPS diagnoses by patient (all 145)
# Negative/positive CMT columns require chart review and are filled manually.
# =============================================================================
supp_table4 <- dx_long_ss %>%
  filter(as_pops(genus)) %>%
  mutate(`POPS Diagnosis` = as_label(genus)) %>%
  select(`Patient ID` = pid, `POPS Diagnosis`, `How Diagnosis Was Made` = method) %>%
  mutate(`CMT Testing` = NA_character_) %>%
  distinct() %>%
  arrange(`Patient ID`, `POPS Diagnosis`)

cat("\n=== SUPPLEMENTARY TABLE 4: POPS diagnoses by patient ===\n")
cat("Rows:", nrow(supp_table4), "| Patients:", n_distinct(supp_table4$`Patient ID`), "\n")
write.csv(supp_table4, "Outputs/SuppTable4_pops_diagnoses.csv", row.names = FALSE, na = "")

# =============================================================================
# DIAGNOSES MADE BY BOTH mNGS AND CMT (starting point for Supp Table 5, timing;
# send/result intervals are filled in manually)
# =============================================================================
both_modality_dx <- dx_long_ss %>%
  filter(method %in% c("mNGS first or simultaneous", "CMT first")) %>%
  mutate(
    `POPS Diagnosis` = as_label(genus),
    is_pops          = as_pops(genus)
  ) %>%
  select(
    `Patient ID`             = pid,
    `Diagnosis`              = `POPS Diagnosis`,
    `Is POPS`                = is_pops,
    `How Diagnosis Was Made` = method,
    `Organism Category`      = cat
  ) %>%
  distinct() %>%
  arrange(`Patient ID`, `Diagnosis`)

cat("\n=== BOTH MODALITY DIAGNOSES ===\n")
cat("Total diagnoses made by both mNGS and CMT:", nrow(both_modality_dx), "\n")
cat("Unique patients:", n_distinct(both_modality_dx$`Patient ID`), "\n")
cat("POPS diagnoses:", sum(both_modality_dx$`Is POPS`), "\n\n")
print(as.data.frame(both_modality_dx), row.names = FALSE)
write.csv(both_modality_dx, "Outputs/SuppTable5_both_modality_diagnoses.csv",
          row.names = FALSE, na = "")

# =============================================================================
# SUPPLEMENTARY TABLE 6: Positive impacts (n=141)
# `Details` and timing are free-text chart review, filled in manually.
# =============================================================================
supp_table6 <- bind_rows(lapply(1:10, function(i) {
  sot_141 %>%
    filter(`Any Positive Impact` == "Yes") %>%
    select(`Patient ID`,
           Organism = all_of(paste0("Organism ", i)),
           Impact   = all_of(paste0("Impact ", i))) %>%
    mutate(Organism = as.character(Organism), Impact = as.character(Impact)) %>%
    filter(!is.na(Impact) & grepl("Positive Impact", Impact, fixed = TRUE))
})) %>%
  mutate(`Organism With Positive Impact` = trimws(Organism),
         `Impact Category/Categories`    = Impact,
         Details                         = NA_character_) %>%
  select(`Patient ID`, `Organism With Positive Impact`,
         `Impact Category/Categories`, Details) %>%
  arrange(`Patient ID`)

cat("\n=== SUPPLEMENTARY TABLE 6: Positive impacts ===\n")
cat("Rows:", nrow(supp_table6), "| Patients:", n_distinct(supp_table6$`Patient ID`), "\n")
write.csv(supp_table6, "Outputs/SuppTable6_positive_impact.csv", row.names = FALSE, na = "")

# =============================================================================
# SUPPLEMENTARY TABLE 7: Negative impacts (n=141)
# `Details` and timing are free-text chart review, filled in manually.
# =============================================================================
supp_table7 <- bind_rows(lapply(1:10, function(i) {
  sot_141 %>%
    select(`Patient ID`,
           Organism = all_of(paste0("Organism ", i)),
           Impact   = all_of(paste0("Impact ", i))) %>%
    mutate(Organism = as.character(Organism), Impact = as.character(Impact)) %>%
    filter(!is.na(Impact) & grepl("Negative Impact", Impact, fixed = TRUE))
})) %>%
  mutate(`Organism With Negative Impact` = trimws(Organism),
         `Impact Category/Categories`    = Impact,
         Details                         = NA_character_) %>%
  select(`Patient ID`, `Organism With Negative Impact`,
         `Impact Category/Categories`, Details) %>%
  arrange(`Patient ID`)

cat("\n=== SUPPLEMENTARY TABLE 7: Negative impacts ===\n")
cat("Rows:", nrow(supp_table7), "| Patients:", n_distinct(supp_table7$`Patient ID`), "\n")
cat("Patients with unnecessary diagnostics:",
    n_distinct(supp_table7$`Patient ID`[grepl("Unnecessary diagnostic",
                                              supp_table7$`Impact Category/Categories`)]), "\n")
cat("Patients with unnecessary treatment:",
    n_distinct(supp_table7$`Patient ID`[grepl("Unnecessary Treatment",
                                              supp_table7$`Impact Category/Categories`)]), "\n")
write.csv(supp_table7, "Outputs/SuppTable7_negative_impact.csv", row.names = FALSE, na = "")

# =============================================================================
# NOTE-CONTENT SUBANALYSIS (text)
# Does explicit mention of mNGS, POPS organisms, or non-POPS organisms in the
# primary-team note relate to POPS diagnosis, positive impact, and the
# POPS-prompt GPT-4o score?
# =============================================================================
note_vars <- c("mNGS mentioned in the note",
               "POPS organism mentioned in the note",
               "Non-POPS organism mentioned in the note")

# Patients with an available note (SOT141 has none), excluding the
# POPS-prompt engineering patients
sot_notes <- sot_versa %>%
  filter(if_all(all_of(note_vars), ~ .x %in% c("Yes", "No")),
         !`Patient ID` %in% pops_eng_ids)

# n (%) with the outcome among note-mention Yes vs No, chi-squared test
compare_binary <- function(data, mention_col, outcome_col, outcome_label) {
  d   <- data %>% filter(!is.na(.data[[outcome_col]]))
  yes <- d[[outcome_col]][d[[mention_col]] == "Yes"]
  no  <- d[[outcome_col]][d[[mention_col]] == "No"]
  p   <- chisq.test(table(d[[mention_col]], d[[outcome_col]]))$p.value
  data.frame(Comparison = paste0(outcome_label, " by ", mention_col),
             N          = nrow(d),
             Mentioned     = sprintf("%d/%d (%.1f%%)", sum(yes), length(yes), 100 * mean(yes)),
             Not_mentioned = sprintf("%d/%d (%.1f%%)", sum(no),  length(no),  100 * mean(no)),
             P          = fmt_pval(p), stringsAsFactors = FALSE)
}

# Median (IQR) POPS-prompt score among note-mention Yes vs No, Mann-Whitney
compare_score <- function(data, mention_col) {
  yes <- data$pops_median[data[[mention_col]] == "Yes"]
  no  <- data$pops_median[data[[mention_col]] == "No"]
  data.frame(Comparison = paste0("POPS-prompt score by ", mention_col),
             N          = nrow(data),
             Mentioned     = paste0("n=", length(yes), ": ", fmt_median_iqr(yes)),
             Not_mentioned = paste0("n=", length(no),  ": ", fmt_median_iqr(no)),
             P          = fmt_pval(wilcox.test(yes, no)$p.value), stringsAsFactors = FALSE)
}

# (1-3) POPS diagnosis, all patients with a note
note_pops_dx <- bind_rows(lapply(note_vars, function(v)
  compare_binary(sot_notes, v, "pops_outcome", "POPS diagnosis")))

# (4-6) Positive impact, excluding the 4 impact-uninterpretable patients
note_impact <- bind_rows(lapply(note_vars, function(v)
  compare_binary(sot_notes %>% filter(!`Patient ID` %in% uninterpretable_ids),
                 v, "utility_outcome", "Positive impact")))

# (7-9) POPS-prompt score
note_score <- bind_rows(lapply(note_vars, function(v)
  compare_score(sot_notes %>% filter(!is.na(pops_median)), v)))

note_results <- bind_rows(note_pops_dx, note_impact, note_score)
cat("\n=== NOTE-CONTENT SUBANALYSIS ===\n")
print(note_results, row.names = FALSE)
write.csv(note_results, "Outputs/note_content_subanalysis.csv", row.names = FALSE)

# =============================================================================
# SESSION INFO (R and package versions, for reproducibility)
# =============================================================================
writeLines(capture.output(sessionInfo()), "Outputs/sessionInfo.txt")

