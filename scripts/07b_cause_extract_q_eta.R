# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 07 (Causal inference): Extracts CAUSE q and eta posteriors
# Manuscript: Table S7
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/lcm/CAUSE_q_eta_summary.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 07b_cause_extract_q_eta.R
# Extracts CAUSE's q (sharing-mixture proportion) and eta (sharing effect)
# posterior summaries from the saved fit objects -- 07_lcm_cause.R's
# parse_cause_result() never extracted these, so the q/eta numbers cited in
# presentation.html were never backed by a saved file. Re-derives them
# directly from the .rds fit objects (no GWAS re-run needed).
#
# summary.cause() returns $quants = list(sharing_model_matrix, causal_model_matrix),
# each a 3x3 matrix: rows = c(median, lower, upper), cols = c("gamma","eta","q").

library(cause)
library(data.table)

res_dir <- "C:/AD_Schizo/results/lcm"

extract_q_eta <- function(rds_path, label) {
  res <- readRDS(rds_path)
  s <- summary(res, ci_size = 0.95)
  sharing <- s$quants[[1]]
  causal  <- s$quants[[2]]
  cat("\n===", label, "=== (z=", s$z, " p=", s$p, ")\n")
  print(s$tab)
  rbind(
    data.table(direction = label, model = "sharing",
               gamma_med = sharing[1,"gamma"], gamma_lo = sharing[2,"gamma"], gamma_hi = sharing[3,"gamma"],
               eta_med   = sharing[1,"eta"],   eta_lo   = sharing[2,"eta"],   eta_hi   = sharing[3,"eta"],
               q_med     = sharing[1,"q"],     q_lo     = sharing[2,"q"],     q_hi     = sharing[3,"q"]),
    data.table(direction = label, model = "causal",
               gamma_med = causal[1,"gamma"], gamma_lo = causal[2,"gamma"], gamma_hi = causal[3,"gamma"],
               eta_med   = causal[1,"eta"],   eta_lo   = causal[2,"eta"],   eta_hi   = causal[3,"eta"],
               q_med     = causal[1,"q"],     q_lo     = causal[2,"q"],     q_hi     = causal[3,"q"])
  )
}

out <- rbindlist(list(
  extract_q_eta(file.path(res_dir, "cause_AD_SCZ_ldpruned.rds"), "AD_to_SCZ"),
  extract_q_eta(file.path(res_dir, "cause_SCZ_AD_ldpruned.rds"), "SCZ_to_AD")
))

fwrite(out, file.path(res_dir, "CAUSE_q_eta_summary.tsv"), sep = "\t")
cat("\nSaved:", file.path(res_dir, "CAUSE_q_eta_summary.tsv"), "\n")
print(out)
