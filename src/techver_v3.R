# TECH-VER: reproduce v3 base_incremental.csv (4 strategies) to 1e-6
MODEL_DIR <- "./v3/model"; source(file.path(MODEL_DIR, "psm.R"))
v0 <- read_inputs()$v; fx <- v0[["kzt_per_usd"]]
inc <- run_model(v0, FALSE)$incremental; inc$icer_usd <- inc$icer / fx; inc$icer_vs_gem_usd <- inc$icer_vs_gem / fx
ref <- read.csv("./v3/out_ref/base_incremental.csv", stringsAsFactors = FALSE)
m <- merge(ref, inc, by = "key", suffixes = c("_ref", "_new"))
num <- c("cost", "qaly", "ly", "icer", "icer_vs_gem", "icer_usd", "icer_vs_gem_usd")
res <- do.call(rbind, lapply(num, function(k) { a <- m[[paste0(k, "_ref")]]; b <- m[[paste0(k, "_new")]]
  data.frame(key = m$key, metric = k, ref = a, new = b, rel_diff = ifelse(is.na(a) & is.na(b), 0, abs(a - b) / pmax(abs(a), 1e-12))) }))
res <- rbind(res, data.frame(key = m$key, metric = "status_match", ref = NA, new = NA, rel_diff = as.numeric(m$status_ref != m$status_new)))
write.csv(res, "./out/techver_v3_reproduction.csv", row.names = FALSE)
cat(sprintf("max relative difference = %.3e ; status mismatches = %d\n", max(res$rel_diff[res$metric != "status_match"], na.rm = TRUE), sum(res$rel_diff[res$metric == "status_match"])))
print(inc[, c("strategy", "cost", "qaly", "status", "icer")], digits = 12)
