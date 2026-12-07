# DV-49 check (author request 09.11.2026): hand-foot syndrome (excluded by the >=5% rule; max 4.0%) put back into the model
# with the previous inputs (v3/model/inputs.csv: p_hfs_cap 0.04, Cunningham 2009; du_hfs -0.116, Lloyd 2006). One line in Appendix S5.
MODEL_DIR <- "./model"; source(file.path(MODEL_DIR, "psm.R"))
v0 <- read_inputs()$v; v3 <- read_inputs("./v3/model/inputs.csv")$v
lam <- v0[["thr_usd_base"]] * v0[["kzt_per_usd"]]
one <- function(v, lab) { b <- run_model(v, keep_trace = FALSE); s <- b$summary; inc <- b$incremental
  i <- function(k) which(s$key == k)
  data.frame(analysis = lab, strategy = s$strategy, cost = s$cost, qaly = s$qaly, status = inc$status[match(s$strategy, inc$strategy)],
             optimal_075 = s$strategy[which.max(lam * s$qaly - s$cost)],
             icer_cap_vs_gem_usd = (s$cost[i("CAP")] - s$cost[i("GEM")]) / (s$qaly[i("CAP")] - s$qaly[i("GEM")]) / v0[["kzt_per_usd"]]) }
vH <- v0; for (p in c("du_hfs", "p_hfs_gem", "p_hfs_erl", "p_hfs_cap")) vH[[p]] <- v3[[p]]
res <- rbind(one(v0, "base (DV-49: no hand-foot syndrome)"), one(vH, "hand-foot syndrome added (GEM-CAP 4.0%, du -0.116)"))
write.csv(res, "./out/check_hfs.csv", row.names = FALSE); print(res)
