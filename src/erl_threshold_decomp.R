# Decomposition of the change in the erlotinib threshold price (GEM-ERL optimal at 0.75x GDP per capita)
# between the previous base (R01A day case, 1 case in GEM induction) and the current base (R01A inpatient, 2 induction cases).
MODEL_DIR <- "./model"; source(file.path(MODEL_DIR, "psm.R"))
v0 <- read_inputs()$v; ST <- names(STRATS); pe <- v0[["price_erl100"]]
lam <- v0[["thr_usd_base"]] * v0[["kzt_per_usd"]]
thr <- function(v) { f <- function(p) { vv <- v; vv[["price_erl100"]] <- p; r <- run_strategy(vv, "ERL", FALSE); c(r$cost, r$qaly) }
  e0 <- f(0); e1 <- f(1); m <- run_model(v, FALSE)$summary; oth <- max(lam * m$qaly[m$key != "ERL"] - m$cost[m$key != "ERL"])
  (lam * e0[2] - oth - e0[1]) / (e1[1] - e0[1]) }
cases_disc <- function(v, s) { vv <- v; vv[["c_case_r01a"]] <- 1; vv[["costing_approach"]] <- 3
  r1 <- run_strategy(vv, s, FALSE)$cost_parts[["gem_or_kzg"]]; vv[["c_case_r01a"]] <- 0; r1 - run_strategy(vv, s, FALSE)$cost_parts[["gem_or_kzg"]] }
b_unit <- function(v) { f <- function(p) { vv <- v; vv[["price_erl100"]] <- p; run_strategy(vv, "ERL", FALSE)$cost }; f(1) - f(0) }
day <- v0[["c_r01a_day"]]; inp <- v0[["c_r01a_inpatient"]]
V <- function(c, ic) { v <- v0; v[["c_case_r01a"]] <- c; v[["gem_induction_cases"]] <- ic; v }
p00 <- thr(V(day, 1)); p01 <- thr(V(day, 2)); p11 <- thr(V(inp, 2)); p10 <- thr(V(inp, 1))
vB <- V(inp, 2); dE <- cases_disc(vB, "ERL"); dG <- cases_disc(vB, "GEM"); bu <- b_unit(vB)
pct <- function(x) 100 * x / pe
D <- data.frame(item = c(
  "Threshold, previous base (R01A day case; 1 case in GEM induction)",
  "Threshold, R01A day case; 2 cases in GEM induction",
  "Threshold, current base (R01A inpatient case; 2 cases in GEM induction)",
  "Threshold, R01A inpatient case; 1 case in GEM induction (alternative order)",
  "Step 1: GEM induction 1 -> 2 cases (at day tariff)",
  "Step 2: R01A day -> inpatient tariff (with 2 induction cases)",
  "Step 2 analytic check: -(inpatient - day) x (discounted cases GEM-ERL - GEM) / erlotinib units per patient",
  "Alternative order: tariff step with 1 induction case",
  "Alternative order: induction step at inpatient tariff",
  "Discounted KZG cases per patient, GEM-ERL (current base)",
  "Discounted KZG cases per patient, GEM (current base)",
  "Discounted erlotinib 100-mg units per patient (cost per 1 KZT of price)",
  "Ceiling price per 100 mg, KZT"),
  value_kzt = c(p00, p01, p11, p10, p01 - p00, p11 - p01, -(inp - day) * (dE - dG) / bu, p10 - p00, p11 - p10, dE, dG, bu, pe))
D$pct_ceiling <- ifelse(seq_len(nrow(D)) <= 9, pct(D$value_kzt), NA)
# ---- DV-49 (09.11.2026): change in the threshold from the AE update (same current base) ----
v3 <- read_inputs("./v3/model/inputs.csv")$v
vH <- v0; for (p in c("du_hfs", "p_hfs_gem", "p_hfs_erl", "p_hfs_cap")) vH[[p]] <- v3[[p]]                 # hand-foot syndrome back
vP <- vH; for (p in grep("^p_(nv|thromb|anaem)_", names(v0), value = TRUE)) vP[[p]] <- 0                   # new AEs off = pre-DV-49 AE set
q0 <- thr(vP); q1 <- thr(vH); q2 <- thr(v0)
D2 <- data.frame(item = c("DV-49: threshold, pre-DV-49 AE set (with hand-foot syndrome; no nausea/vomiting, thrombocytopenia, anaemia)",
  "DV-49: threshold, new AEs added, hand-foot syndrome kept", "DV-49: threshold, current base (new AEs; hand-foot syndrome removed)",
  "DV-49 step A: new AEs (nausea/vomiting, thrombocytopenia, anaemia)", "DV-49 step B: hand-foot syndrome removed",
  "DV-49 alternative order: hand-foot syndrome removed first", "DV-49 alternative order: new AEs second"),
  value_kzt = c(q0, q1, q2, q1 - q0, q2 - q1, NA, NA))
qa <- { vv <- vP; for (p in c("p_hfs_cap", "p_hfs_gem", "p_hfs_erl")) vv[[p]] <- 0; thr(vv) }
D2$value_kzt[6] <- qa - q0; D2$value_kzt[7] <- q2 - qa
D2$pct_ceiling <- pct(D2$value_kzt); D <- rbind(D, D2)
write.csv(D, "./out/erl_threshold_decomposition.csv", row.names = FALSE); print(D)
