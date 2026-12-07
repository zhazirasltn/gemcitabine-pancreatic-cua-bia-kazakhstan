# Sensitivity check requested by the authors (7 Oct 2026): GEMOX grade 3 sensory neuropathy 10% (Poplin 2009 Results text)
# instead of 25% (Poplin 2009 Table 3, base case). Reported for the base case (rule 1, inpatient) and S3 (rule 2, day hospital).
MODEL_DIR <- "./model"; source(file.path(MODEL_DIR, "psm.R"))
I <- read_inputs(); v0 <- I$v
thr <- 0.75 * v0[["gdp_pc_usd"]] * v0[["kzt_per_usd"]]
one <- function(v, lab) {
  b <- run_model(v, keep_trace = FALSE); s <- b$summary; inc <- b$incremental
  nmb <- s$qaly * thr - s$cost
  data.frame(analysis = lab, strategy = s$strategy, cost = s$cost, qaly = s$qaly,
             status = inc$status[match(s$strategy, inc$strategy)], optimal_075 = s$strategy[which.max(nmb)])
}
out <- list()
for (pn in c(0.25, 0.10)) for (rule in 1:2) {
  v <- v0; v[["p_neuro_ox"]] <- pn; v[["case_rule"]] <- rule; if (rule == 2) v[["c_case_r01a"]] <- v0[["c_r01a_day"]]   # rule 2 = S3 (day hospital)
  out[[length(out) + 1]] <- one(v, sprintf("p_neuro_ox=%.2f; rule %d", pn, rule))
}
res <- do.call(rbind, out)
write.csv(res, "./out/dsa_gemox_neuropathy.csv", row.names = FALSE)
print(res)
