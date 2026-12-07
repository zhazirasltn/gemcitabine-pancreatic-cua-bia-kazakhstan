# Check (12.10.2026): with vial_wastage = 0 the model's IV drug cost per cycle reproduces the official cost of the
# chemotherapy scheme codes (DSM-291 Annex 52; Order No.76 Annex 1 to Annex 9 of DSM-170) to within 1 KZT.
MODEL_DIR <- "./model"; source(file.path(MODEL_DIR, "psm.R"))
I <- read_inputs(); v <- I$v; v[["vial_wastage"]] <- 0
xt <- read.csv("./data/xt_codes_pancreas_v4.csv", stringsAsFactors = FALSE)
g <- gem_dose_cost(v); o <- ox_dose_cost(v); c1 <- cis_dose_cost(v)
model <- c(GEM = 3 * g, `GEM-CAP` = 3 * g, GEMOX = g + o, GP = 2 * (g + c1), `GEM-ERL` = 3 * g)
res <- data.frame(strategy = xt$strategy, xt_code = xt$xt_code, official = xt$official_cost_kzt_per_cycle, model = unname(model[xt$strategy]))
res$diff <- res$model - res$official; res$pass_1kzt <- abs(res$diff) <= 1
cis_per_mg <- c(vial50 = v[["price_cis50"]] / 50, vial20 = v[["price_cis20"]] / 20)
res$note <- ""; res$note[res$strategy == "GP"] <- sprintf("cisplatin per mg used: %.4f (50-mg vial %.2f/50); 20-mg vial %.4f per mg", min(cis_per_mg), v[["price_cis50"]], cis_per_mg[["vial20"]])
# whole-vial cost per cycle for comparison (scenario)
vw <- I$v; vw[["vial_wastage"]] <- 1
res$model_whole_vials <- unname(c(GEM = 3 * gem_dose_cost(vw), `GEM-CAP` = 3 * gem_dose_cost(vw), GEMOX = gem_dose_cost(vw) + ox_dose_cost(vw),
                                  GP = 2 * (gem_dose_cost(vw) + cis_dose_cost(vw)), `GEM-ERL` = 3 * gem_dose_cost(vw))[xt$strategy])
write.csv(res, "./out/check_xt_costs.csv", row.names = FALSE); print(res)
