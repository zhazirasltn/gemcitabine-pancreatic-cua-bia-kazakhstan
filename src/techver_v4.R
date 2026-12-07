# TECH-VER: v4 model code with the v3 inputs file must reproduce v3 base_incremental.csv (4 strategies) to 1e-6
MODEL_DIR <- "./model"; source(file.path(MODEL_DIR, "psm.R"))
v3 <- read_inputs("./v3/model/inputs.csv")$v
inc <- run_model(v3, FALSE, st = STRATS[c("GEM", "CAP", "OX", "ERL")])$incremental
ref <- read.csv("./v3/out_ref/base_incremental.csv", stringsAsFactors = FALSE)
m <- merge(ref, inc, by = "key", suffixes = c("_ref", "_new"))
d <- sapply(c("cost", "qaly", "ly"), function(k) max(abs(m[[paste0(k, "_ref")]] - m[[paste0(k, "_new")]]) / abs(m[[paste0(k, "_ref")]])))
res <- data.frame(check = c(paste0("max_rel_diff_", names(d)), "status_mismatches"), value = c(d, sum(m$status_ref != m$status_new)))
res$pass <- c(d < 1e-6, res$value[4] == 0); print(res)
write.csv(res, "./out/techver_v4_vs_v3.csv", row.names = FALSE)
