# v4 analyses (Phases 2-5): base case, one-way DSA, scenarios (S1-S10), erlotinib price threshold, KZG breakevens,
# PSA (CEAC/CEAF/EVPI), budget impact (EROP mix, worlds A-D) and validation against the registry.
# Five strategies: GEM, GEM-CAP, GEMOX, GP, GEM-ERL. Methods as v3 (analyses_v3.R); no new methods.
# Base-case costing (from 01.07.2026): KZG R01A inpatient case per cycle + chemotherapy drugs at ceiling price (costing_approach 3).
MODEL_DIR <- "./model"; source(file.path(MODEL_DIR, "psm.R"))
I <- read_inputs(); v0 <- I$v; tabI <- I$table
OUT <- "./out"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
wcsv <- function(x, f) write.csv(x, file.path(OUT, f), row.names = FALSE)
fx <- v0[["kzt_per_usd"]]; lam0 <- v0[["thr_usd_base"]] * fx; ST <- names(STRATS)
THR <- data.frame(label = c("0.58x", "0.75x (base)", "1x", "1.5x", "3x"), usd = c(v0[["thr_usd_low"]], v0[["thr_usd_base"]], v0[["thr_usd_1x"]], v0[["thr_usd_1_5x"]], v0[["thr_usd_3x"]]))
mod <- function(...) { v <- v0; a <- list(...); for (k in names(a)) v[[k]] <- a[[k]]; v }
xs <- function(m) { s <- m$summary; c(setNames(s$cost, paste0("cost_", s$key)), setNames(s$qaly, paste0("qaly_", s$key)), setNames(s$ly, paste0("ly_", s$key))) }
nmb <- function(x, s, lam) lam * x[[paste0("qaly_", s)]] - x[[paste0("cost_", s)]]
opt_at <- function(x, lam) ST[which.max(sapply(ST, function(s) nmb(x, s, lam)))]
icer <- function(x, a, b) (x[[paste0("cost_", a)]] - x[[paste0("cost_", b)]]) / (x[[paste0("qaly_", a)]] - x[[paste0("qaly_", b)]])
inmb <- function(x, a, b, lam) nmb(x, a, lam) - nmb(x, b, lam)
frontier_str <- function(inc) paste(sprintf("%s: %s", inc$strategy, inc$status), collapse = "; ")
PAIRS <- list(c("GP", "GEM"), c("OX", "CAP"), c("CAP", "GEM"), c("ERL", "CAP"))
PRE <- function(v = v0) { v[["costing_approach"]] <- 1; v[["ae_cost_per_event"]] <- v[["c_kzg_r06a_inpatient"]]; v }   # pre-reform payment (Jan-Jun 2026): G01C inpatient case (c_kzg_g01c_case), R06A inpatient per AE
S3V <- function(v = v0) { v[["case_rule"]] <- 2; v[["c_case_r01a"]] <- v[["c_r01a_day"]]; v }   # S3: per-administration-day rule, possible only in day-hospital care (DSM-309: continuous stay = one case)
modp <- function(v, ...) { a <- list(...); for (k in names(a)) v[[k]] <- a[[k]]; v }
pname <- function(p) paste(SNAME[[p[1]]], "vs", SNAME[[p[2]]])
med <- function(S, t) { i <- which(S < 0.5)[1]; t[i - 1] + (S[i - 1] - 0.5) / (S[i - 1] - S[i]) * (t[i] - t[i - 1]) }

# ===== 1. BASE CASE =====
base <- run_model(v0); xb <- xs(base)
bt <- do.call(rbind, lapply(ST, function(s) { r <- base$res[[s]]; tr <- r$trace
  data.frame(key = s, strategy = SNAME[[s]], cost = r$cost, qaly = r$qaly, ly = r$ly, ly_undisc = r$ly_undisc, qaly_undisc = r$qaly_undisc,
             pf_years_undisc = r$pf_years_undisc, pd_years_undisc = r$pd_years_undisc, kzg_cases_undisc = r$courses_undisc, qaly_ae = r$q_ae,
             median_os_months = med(tr$OS, tr$t_months), median_pfs_months = med(tr$PFS, tr$t_months), os_12m = approx(tr$t_months, tr$OS, xout = 12)$y, t(r$cost_parts)) }))
wcsv(bt, "base_results.csv")
inc <- base$incremental; inc$icer_usd <- inc$icer / fx; inc$icer_vs_gem_usd <- inc$icer_vs_gem / fx
inc$dominated_by <- NA
for (i in which(inc$status == "dominated")) { s <- inc$key[i]; d <- ST[sapply(ST, function(o) o != s && xb[[paste0("cost_", o)]] <= xb[[paste0("cost_", s)]] && xb[[paste0("qaly_", o)]] >= xb[[paste0("qaly_", s)]])]
  inc$dominated_by[i] <- paste(SNAME[d], collapse = ", ") }
wcsv(inc, "base_incremental.csv")
pairs <- expand.grid(a = ST, b = ST, stringsAsFactors = FALSE); pairs <- pairs[pairs$a != pairs$b, ]
pw <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) { a <- pairs$a[i]; b <- pairs$b[i]
  data.frame(comparison = paste(SNAME[[a]], "vs", SNAME[[b]]), dC = xb[[paste0("cost_", a)]] - xb[[paste0("cost_", b)]], dQ = xb[[paste0("qaly_", a)]] - xb[[paste0("qaly_", b)]],
             dLY = xb[[paste0("ly_", a)]] - xb[[paste0("ly_", b)]], icer_kzt = icer(xb, a, b), INMB_base = inmb(xb, a, b, lam0)) }))
pw$icer_usd <- pw$icer_kzt / fx; wcsv(pw, "base_pairwise.csv")
nm <- do.call(rbind, lapply(seq_len(nrow(THR)), function(i) { lam <- THR$usd[i] * fx
  d <- data.frame(threshold = THR$label[i], usd = THR$usd[i], kzt = lam); for (s in ST) d[[paste0("NMB_", s)]] <- nmb(xb, s, lam)
  d$optimal <- SNAME[[opt_at(xb, lam)]]; d }))
wcsv(nm, "base_nmb.csv")

# ===== 2. ONE-WAY DSA =====
row_of <- function(p) tabI[tabI$parameter == p, ]
ci_beta <- function(m, se) { a <- m * (m * (1 - m) / se^2 - 1); b <- a * (1 - m) / m; qbeta(c(0.025, 0.975), a, b) }
D <- list(); addp <- function(p, lo, hi, basis) D[[length(D) + 1]] <<- data.frame(parameter = p, low = lo, high = hi, basis = basis)
for (p in c("hr_os_erl", "hr_pfs_erl", "hr_os_cap", "hr_pfs_cap", "hr_os_ox", "hr_pfs_ox", "hr_os_gp", "hr_pfs_gp")) { r <- row_of(p); addp(p, as.numeric(r$low), as.numeric(r$high), "95% CI") }
for (p in c("u_pf", "u_pd")) { r <- row_of(p); ci <- ci_beta(r$value, as.numeric(r$se)); addp(p, ci[1], ci[2], "95% CI (beta)") }
AES_IN <- AES[paste0("du_", AES) %in% tabI$parameter]   # DV-49: AEs present in inputs
for (a in AES_IN) { r <- row_of(paste0("du_", a))
  if (a %in% c("thromb", "anaem")) addp(r$parameter, v0[["du_neut"]], 0, "0 to du_neut [ASSUMP]") else
  addp(r$parameter, as.numeric(r$value) - 1.96 * as.numeric(r$se), min(0, as.numeric(r$value) + 1.96 * as.numeric(r$se)), "95% CI") }
for (p in c("p_anaem_erl", "p_nv_erl")) { r <- row_of(p); addp(p, as.numeric(r$low), as.numeric(r$high), "0 to highest modelled arm [ASSUMP]") }
addp("ae_duration_days", 7, 28, "range"); addp("ae_cost_per_event", v0[["c_r01a_day"]], v0[["c_r01a_inpatient"]], "R01A day case (base) to R01A inpatient case (DV-55)")
addp("c_2l_course", 0.5 * v0[["c_2l_course"]], 1.5 * v0[["c_2l_course"]], "+/-50% [ASSUMP proxy]")
addp("price_erl100", as.numeric(row_of("price_erl100")$low), v0[["price_erl100"]], "25-100% of ceiling")
for (p in c("price_gem1000", "price_gem200", "price_cap500", "price_ox50", "price_cis50", "price_cis20")) addp(p, 0.8 * v0[[p]], v0[[p]], "80-100% of ceiling (purchase price <= ceiling, DSM-291 p.142)")
for (p in c("bsa", "rdi", "cap_mg_m2_bid", "ox_mg_m2")) { r <- row_of(p); addp(p, as.numeric(r$low), as.numeric(r$high), "range in inputs") }
for (p in c("ox_kzg_per_course", "gp_kzg_per_course", "kzg_per_cycle_GEM", "kzg_per_cycle_CAP", "kzg_per_cycle_ERL")) addp(p, 0.5, 2, "0.5-2 KZG cases per cycle [ASSUMP] (DV-52)")
addp("gem_induction_cases", 1, 2, "1-2 cases in the 8-week GEM induction [ASSUMP]")
addp("oral_dispense_cases", 0, 1, "0-1 extra R01A day case per cycle for tablet dispensing (GEM-CAP, GEM-ERL) [ASSUMP]")
for (p in c("c_case_r01a", "c_oncologist", "c_cbc", "c_biochem", "c_ca199", "c_ct_chest", "c_ct_abd", "c_pall_bedday", "c_pall_mobile")) addp(p, 0.8 * v0[[p]], 1.2 * v0[[p]], "+/-20%")
for (p in c("n_biochem_per_cycle", "n_onc_per_cycle", "n_ca199_per_cycle", "ct_interval_weeks", "pd_mobile_visits_week", "pd_onc_visits_week", "terminal_beddays", "p_second_line", "n_kzg_second_line")) { r <- row_of(p); addp(p, as.numeric(r$low), as.numeric(r$high), "range in inputs") }
addp("disc_cost", 0, 0.05, "0-5%"); addp("disc_qaly", 0, 0.05, "0-5%"); addp("kzt_per_usd", as.numeric(row_of("kzt_per_usd")$low), as.numeric(row_of("kzt_per_usd")$high), "NBK range")
for (e in c("os", "pfs")) for (k in 1:3) { th <- v0[[sprintf("%s_gengamma_theta%d", e, k)]]; se <- sqrt(v0[[sprintf("%s_gengamma_cov%d%d", e, k, k)]]); addp(sprintf("%s_gengamma_theta%d", e, k), th - 1.96 * se, th + 1.96 * se, "theta +/- 1.96 SE") }
DSA <- do.call(rbind, D)
set_par <- function(v, p, x) { if (grepl("_gengamma_theta", p)) { e <- sub("_gengamma.*", "", p); k <- as.integer(sub(".*theta", "", p)); v[[paste0(e, "_gengamma_", c("mu", "sigma", "Q")[k])]] <- if (k == 2) exp(x) else x } else v[[p]] <- x; v }
res1 <- do.call(rbind, lapply(seq_len(nrow(DSA)), function(i) { p <- DSA$parameter[i]
  do.call(rbind, lapply(c("low", "high"), function(side) { v <- set_par(v0, p, DSA[[side]][i]); m <- run_model(v, FALSE); x <- xs(m); lam <- v[["thr_usd_base"]] * v[["kzt_per_usd"]]
    d <- data.frame(parameter = p, side = side, value = DSA[[side]][i], basis = DSA$basis[i])
    for (pp in PAIRS) d[[paste0("INMB_", pp[1], "_vs_", pp[2])]] <- inmb(x, pp[1], pp[2], lam)
    d$status_GP <- m$incremental$status[m$incremental$key == "GP"]; d$status_OX <- m$incremental$status[m$incremental$key == "OX"]
    d$optimal <- SNAME[[opt_at(x, lam)]]; d })) }))
wcsv(res1, "dsa_oneway.csv")

# ===== 3. SCENARIOS (S1-S10) =====
scen <- function(id, name, v, note = "") { m <- run_model(v, FALSE); x <- xs(m); lam <- v[["thr_usd_base"]] * v[["kzt_per_usd"]]; inc <- m$incremental
  d <- data.frame(id = id, scenario = name)
  for (s in ST) { d[[paste0("cost_", s)]] <- x[[paste0("cost_", s)]]; d[[paste0("qaly_", s)]] <- x[[paste0("qaly_", s)]] }
  for (pp in PAIRS) d[[paste0("ICER_", pp[1], "_vs_", pp[2])]] <- icer(x, pp[1], pp[2])
  d$GP_status <- inc$status[inc$key == "GP"]; d$OX_status <- inc$status[inc$key == "OX"]; d$frontier <- frontier_str(inc)
  for (i in seq_len(nrow(THR))) d[[paste0("optimal_", THR$label[i])]] <- SNAME[[opt_at(x, THR$usd[i] * v[["kzt_per_usd"]])]]
  d$note <- note; d }
# S8 real-world survival: one HR on the GEM baseline so that modelled GEM median OS = registry median (0.33 y)
t_reg <- v0[["reg_median_os_years"]] * v0[["days_per_year"]] / v0[["days_per_month"]]
S_reg <- S_dist(t_reg, v0, "os", v0[["dist_os"]]); hr_rw <- log(0.5) / log(S_reg)
chk <- { v <- mod(baseline_hr_scale_os = hr_rw, baseline_hr_scale_pfs = hr_rw); tr <- run_strategy(v, "GEM")$trace; med(tr$OS, tr$t_months) / (v0[["days_per_year"]] / v0[["days_per_month"]]) }
wcsv(data.frame(item = c("Registry median OS, years", "Registry median OS, months", "Baseline GEM S(t) at that time", "Scaling HR (OS and PFS)", "Modelled GEM median OS after scaling, years (incl. background mortality)"),
                value = c(v0[["reg_median_os_years"]], t_reg, S_reg, hr_rw, chk)), "scenario_realworld_hr.csv")
pe <- v0[["price_erl100"]]
bnd <- function(p, side) as.numeric(row_of(p)[[side]])
prog_cases <- sapply(ST, function(k) base$res[[k]]$courses_undisc)
reg_mult <- sapply(ST, function(k) v0[[paste0("reg_hosp_", k)]] / prog_cases[[k]])
v_reg <- v0; for (k in ST) v_reg[[paste0("case_mult_", k)]] <- reg_mult[[k]]
wcsv(data.frame(strategy = unname(SNAME[ST]), modelled_cases = prog_cases, registry_hospitalisations = sapply(ST, function(k) v0[[paste0("reg_hosp_", k)]]), multiplier = reg_mult), "scenario_registry_cases.csv")
tot_trial_v <- function(v = v0) {   # DV-51: per-strategy cap chosen so that the modelled mean time on treatment equals the trial value (root search)
  tgt <- c(GEM = v[["tot_mean_days_gem"]], CAP = v[["tot_mean_days_cap"]], OX = v[["tot_mean_days_ox"]], GP = v[["tot_mean_days_gp"]], ERL = v[["tot_mean_days_erl"]])
  for (k in ST) { f <- function(cd_) { vv <- v; vv[[paste0("tot_cap_days_", k)]] <- cd_; run_strategy(vv, k, FALSE)$tot_days_undisc - tgt[[k]] }
    v[[paste0("tot_cap_days_", k)]] <- uniroot(f, c(1, v[["horizon_years"]] * v[["days_per_year"]]), tol = 1e-6)$root }
  v }
VTOT <- tot_trial_v(); VQ4 <- mod(ox_schedule = 1)
# round 3 (N3): GEM-CAP and GEM-ERL time on treatment = trial GEM ToT x (modelled until-progression ToT of the strategy / of GEM) [ASSUMP]
tot_base <- sapply(ST, function(k) base$res[[k]]$tot_days_undisc)
v_prop <- v0; v_prop[["tot_mean_days_cap"]] <- v0[["tot_mean_days_gem"]] * tot_base[["CAP"]] / tot_base[["GEM"]]
v_prop[["tot_mean_days_erl"]] <- v0[["tot_mean_days_gem"]] * tot_base[["ERL"]] / tot_base[["GEM"]]
VTOT2 <- tot_trial_v(v_prop)
tg <- function(v) c(GEM = v[["tot_mean_days_gem"]], CAP = v[["tot_mean_days_cap"]], OX = v[["tot_mean_days_ox"]], GP = v[["tot_mean_days_gp"]], ERL = v[["tot_mean_days_erl"]])
wcsv(data.frame(strategy = unname(SNAME[ST]), target_mean_days = sapply(ST, function(k) tg(v0)[[k]]),
  cap_days = sapply(ST, function(k) VTOT[[paste0("tot_cap_days_", k)]]), base_mean_days = tot_base,
  check_mean_days = sapply(ST, function(k) run_strategy(VTOT, k, FALSE)$tot_days_undisc),
  ratio_to_gem_base = tot_base / tot_base[["GEM"]], target_mean_days_prop = sapply(ST, function(k) tg(v_prop)[[k]]),
  cap_days_prop = sapply(ST, function(k) VTOT2[[paste0("tot_cap_days_", k)]]),
  check_mean_days_prop = sapply(ST, function(k) run_strategy(VTOT2, k, FALSE)$tot_days_undisc)), "tot_trial_caps.csv")
SC <- list(scen("Base", "Base case: KZG R01A inpatient case per cycle + official scheme cost (IV drugs) + oral drugs at ceiling price (from 01.07.2026)", v0),
  scen("S1", "Pre-reform payment: G01C inpatient case per cycle, drug inside (Jan-Jun 2026)", PRE()),
  scen("S2", "Day-hospital R01A case instead of round-the-clock inpatient", mod(c_case_r01a = v0[["c_r01a_day"]])),
  scen("S3", "Day hospital, one R01A day case per administration day (GEM 3, GP 2, GEMOX 1 per cycle)", S3V()),
  scen("S4", "Whole vials for IV drugs instead of official scheme cost (no wastage)", mod(vial_wastage = 1)),
  scen("S5a", "Cases per patient = registry hospitalisations (GEM 1.39, GEMOX 1.63, GP 1.49)", v_reg, "GEM value used for GEM-CAP and GEM-ERL [ASSUMP]; drugs unchanged"),
  scen("S5b", "Time on treatment from trials (mean: GEM 87, GEMOX 79, GP 108 days; GEM-CAP and GEM-ERL as GEM)", VTOT, "per-strategy cap matched to trial mean; GEM value for GEM-CAP and GEM-ERL [ASSUMP]; efficacy unchanged"),
  scen("S5b2", sprintf("Time on treatment from trials; GEM-CAP %.0f and GEM-ERL %.0f days (GEM 87 days x modelled ratio to GEM)", tg(v_prop)[["CAP"]], tg(v_prop)[["ERL"]]), VTOT2, "GEM-CAP and GEM-ERL time on treatment proportional to their modelled until-progression time on treatment [ASSUMP]; efficacy unchanged"),
  scen("S5c", "GEMOX KP RK option (a): GEM 1500 + oxaliplatin 85 mg/m2 d1+8 every 4 weeks", VQ4, "one case per 4-week cycle; efficacy as option (b) [ASSUMP]"),
  scen("S6", "Erlotinib price -50%", mod(price_erl100 = 0.5 * pe)),
  scen("S7", "GP OS HR at lower 95% bound", mod(hr_os_gp = bnd("hr_os_gp", "low"))), scen("S7", "GP OS HR at upper 95% bound", mod(hr_os_gp = bnd("hr_os_gp", "high"))),
  scen("S7", "GEMOX OS HR at lower 95% bound", mod(hr_os_ox = bnd("hr_os_ox", "low"))), scen("S7", "GEMOX OS HR at upper 95% bound", mod(hr_os_ox = bnd("hr_os_ox", "high"))),
  scen("S7", "GEM-CAP OS HR at lower 95% bound", mod(hr_os_cap = bnd("hr_os_cap", "low"))), scen("S7", "GEM-CAP OS HR at upper 95% bound", mod(hr_os_cap = bnd("hr_os_cap", "high"))),
  scen("S7", "GP effects from Heinemann 2006 alone (OS and PFS)", mod(hr_os_gp = v0[["hr_os_gp_hein"]], hr_pfs_gp = v0[["hr_pfs_gp_hein"]])),
  scen("S7", "GP effects from Colucci 2010 alone (OS and PFS)", mod(hr_os_gp = v0[["hr_os_gp_col"]], hr_pfs_gp = v0[["hr_pfs_gp_colucci"]])),
  scen("S7", "GEMOX effects from Poplin 2009 alone (OS and PFS)", mod(hr_os_ox = v0[["hr_os_ox_poplin"]], hr_pfs_ox = v0[["hr_pfs_ox_poplin"]])),
  scen("S7", "GEMOX effects from Louvet 2005 alone (OS ITT; PFS per-protocol)", mod(hr_os_ox = v0[["hr_os_ox_louvet"]], hr_pfs_ox = v0[["hr_pfs_ox_louvet"]])),
  scen("S7", "GEM-CAP OS HR pooled from 3 phase 3 trials (0.848)", mod(hr_os_cap = v0[["hr_os_cap_pool3"]])),
  scen("S8", "Gamma distribution (OS and PFS)", mod(dist_os = 2, dist_pfs = 2)), scen("S8", "Lognormal distribution", mod(dist_os = 3, dist_pfs = 3)), scen("S8", "Weibull distribution", mod(dist_os = 4, dist_pfs = 4)),
  scen("S9", "Horizon 3 years", mod(horizon_years = 3)),
  scen("S9", "Discount 0%", mod(disc_cost = 0, disc_qaly = 0)), scen("S9", "Discount 5%", mod(disc_cost = 0.05, disc_qaly = 0.05)),
  scen("S10", sprintf("Real-world survival: GEM baseline scaled by HR %.2f (median 0.33 y)", hr_rw), mod(baseline_hr_scale_os = hr_rw, baseline_hr_scale_pfs = hr_rw), "same HR on OS and PFS [ASSUMP]; relative effects unchanged"))
SCN <- do.call(rbind, SC); wcsv(SCN, "scenarios.csv")

# ===== 4. PRICE THRESHOLD (erlotinib) AND KZG BREAKEVENS =====
price_thr <- function(v, label) {
  f <- function(p) { vv <- v; vv[["price_erl100"]] <- p; r <- run_strategy(vv, "ERL", FALSE); c(r$cost, r$qaly) }
  e0 <- f(0); e1 <- f(1); a <- e0[1]; b <- e1[1] - e0[1]; qE <- e0[2]; x <- xs(run_model(v, FALSE))
  do.call(rbind, lapply(seq_len(nrow(THR)), function(i) { lam <- THR$usd[i] * v[["kzt_per_usd"]]
    others <- sapply(setdiff(ST, "ERL"), function(s) nmb(x, s, lam))
    data.frame(analysis = label, threshold = THR$label[i], price_vs_CAP = (x[["cost_CAP"]] + lam * (qE - x[["qaly_CAP"]]) - a) / b,
               price_optimal = (lam * qE - max(others) - a) / b) })) }
PT <- rbind(price_thr(v0, "Base (R01A + drugs)"), price_thr(PRE(), "Pre-reform (G01C)"))
PT$pct_ceiling_vs_CAP <- 100 * PT$price_vs_CAP / pe; PT$pct_ceiling_optimal <- 100 * PT$price_optimal / pe; wcsv(PT, "price_threshold_erlotinib.csv")
cost_of <- function(v, s) run_strategy(v, s, FALSE)$cost
root <- function(f, lo = 0, hi = 10) { a <- f(lo); b <- f(hi); if (sign(a) == sign(b)) NA else uniroot(f, c(lo, hi))$root }
be_ox <- root(function(k) cost_of(mod(ox_kzg_per_course = k), "OX") - xb[["cost_CAP"]])
be_gp_gem <- root(function(k) { v <- mod(gp_kzg_per_course = k); cost_of(v, "GP") - xb[["cost_GEM"]] - lam0 * (xb[["qaly_GP"]] - xb[["qaly_GEM"]]) })
be_gp_cap <- root(function(k) cost_of(mod(gp_kzg_per_course = k), "GP") - xb[["cost_CAP"]])
be_hr_ox <- root(function(h) { x <- xs(run_model(mod(hr_os_ox = h), FALSE)); x[["qaly_OX"]] - x[["qaly_CAP"]] }, 0.5, 1.0)   # m6: root search (was 0.01 grid)
be_hr_gp <- root(function(h) { x <- xs(run_model(mod(hr_os_gp = h), FALSE)); x[["qaly_GP"]] - x[["qaly_CAP"]] }, 0.5, 1.0)
wcsv(data.frame(item = c("KZG cases per GEMOX course at which GEMOX costs the same as GEM-CAP",
                         "KZG cases per GP course at which GP is cost-effective vs GEM at 0.75x GDP per capita",
                         "KZG cases per GP course at which GP costs the same as GEM-CAP",
                         "Largest GEMOX OS HR at which GEMOX yields more QALYs than GEM-CAP",
                         "Largest GP OS HR at which GP yields more QALYs than GEM-CAP"),
                value = c(be_ox, be_gp_gem, be_gp_cap, be_hr_ox, be_hr_gp)), "breakeven.csv")

# ===== 5. PSA =====
N <- v0[["n_psa"]]; set.seed(v0[["psa_seed"]]); cv_t <- v0[["cv_tariff"]]; cv_r <- v0[["cv_resource"]]
mom_beta <- function(m, se) { a <- m * (m * (1 - m) / se^2 - 1); c(a, a * (1 - m) / m) }
rgam <- function(n, m, cv) rgamma(n, shape = 1 / cv^2, scale = m * cv^2)
se_of <- function(p) as.numeric(tabI$se[tabI$parameter == p])
S <- list()
for (e in c("os", "pfs")) { mu <- sapply(1:3, function(k) v0[[sprintf("%s_gengamma_theta%d", e, k)]])
  Sig <- matrix(sapply(1:9, function(i) v0[[sprintf("%s_gengamma_cov%d%d", e, (i - 1) %/% 3 + 1, (i - 1) %% 3 + 1)]]), 3, 3, byrow = TRUE)
  th <- sweep(matrix(rnorm(N * 3), N, 3) %*% chol(Sig), 2, mu, "+")
  S[[paste0(e, "_gengamma_mu")]] <- th[, 1]; S[[paste0(e, "_gengamma_sigma")]] <- exp(th[, 2]); S[[paste0(e, "_gengamma_Q")]] <- th[, 3] }
for (p in c("hr_os_erl", "hr_pfs_erl", "hr_os_cap", "hr_pfs_cap", "hr_os_ox", "hr_pfs_ox", "hr_os_gp", "hr_pfs_gp")) S[[p]] <- exp(rnorm(N, log(v0[[p]]), se_of(p)))
for (p in c("u_pf", "u_pd")) { ab <- mom_beta(v0[[p]], se_of(p)); S[[p]] <- rbeta(N, ab[1], ab[2]) }
for (a in AES_IN) { ab <- mom_beta(-v0[[paste0("du_", a)]], se_of(paste0("du_", a))); S[[paste0("du_", a)]] <- if (a %in% c("thromb", "anaem")) S[["du_neut"]] else -rbeta(N, ab[1], ab[2])
  for (s in c("gem", "erl", "cap", "ox", "gp")) { p <- paste0("p_", a, "_", s); if (p %in% names(v0) && v0[[p]] > 0) { m <- v0[[p]]; n <- v0[[paste0("n_ae_", s)]]; S[[p]] <- rbeta(N, m * n, (1 - m) * n) } } }
S[["p_second_line"]] <- { m <- v0[["p_second_line"]]; n <- v0[["n_second_line_trial"]]; rbeta(N, m * n, (1 - m) * n) }
TARIFF <- c("c_case_r01a", "c_oncologist", "c_cbc", "c_biochem", "c_ca199", "c_ct_chest", "c_ct_abd", "c_pall_bedday", "c_pall_mobile")
RESOURCE <- c("c_2l_course", "n_biochem_per_cycle", "n_onc_per_cycle", "n_ca199_per_cycle", "ct_interval_weeks", "pd_mobile_visits_week", "pd_onc_visits_week", "terminal_beddays", "n_kzg_second_line", "ae_cost_per_event", "ae_duration_days")
for (p in TARIFF) S[[p]] <- rgam(N, v0[[p]], cv_t); for (p in RESOURCE) S[[p]] <- rgam(N, v0[[p]], cv_r)
S <- as.data.frame(S); wcsv(S, "psa_samples.csv")
t0 <- Sys.time()
R <- do.call(rbind, parallel::mclapply(seq_len(N), function(i) { v <- v0; for (p in names(S)) v[[p]] <- S[[p]][i]; r <- run_model(v, FALSE)$res
  c(sapply(r, `[[`, "cost"), sapply(r, `[[`, "qaly"), sapply(r, `[[`, "ly")) }, mc.cores = 2))
colnames(R) <- c(paste0("cost_", ST), paste0("qaly_", ST), paste0("ly_", ST)); R <- as.data.frame(R); wcsv(R, "psa_results.csv")
qq <- function(x) c(mean = mean(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)))
summ <- do.call(rbind, lapply(ST, function(s) data.frame(strategy = SNAME[[s]], t(qq(R[[paste0("cost_", s)]])), t(qq(R[[paste0("qaly_", s)]])))))
names(summ) <- c("strategy", "cost_mean", "cost_lo", "cost_hi", "qaly_mean", "qaly_lo", "qaly_hi"); wcsv(summ, "psa_summary.csv")
pairp <- function(a, b) { dc <- R[[paste0("cost_", a)]] - R[[paste0("cost_", b)]]; dq <- R[[paste0("qaly_", a)]] - R[[paste0("qaly_", b)]]
  data.frame(comparison = paste(SNAME[[a]], "vs", SNAME[[b]]), dC_mean = mean(dc), dC_lo = quantile(dc, .025), dC_hi = quantile(dc, .975), dQ_mean = mean(dq), dQ_lo = quantile(dq, .025), dQ_hi = quantile(dq, .975),
             P_more_costly_less_effective = mean(dc > 0 & dq < 0), P_dQ_pos = mean(dq > 0), P_cost_effective_base = mean(lam0 * dq - dc > 0), row.names = NULL) }
incp <- do.call(rbind, lapply(PAIRS, function(p) pairp(p[1], p[2]))); incp <- rbind(incp, pairp("OX", "GEM"), pairp("GP", "CAP")); wcsv(incp, "psa_incremental.csv")
C <- as.matrix(R[, paste0("cost_", ST)]); Q <- as.matrix(R[, paste0("qaly_", ST)])
gdp <- v0[["gdp_pc_usd"]]; mult <- seq(0, 5, by = 0.05)
annuity <- sum((1 + v0[["disc_cost"]])^-(0:(v0[["decision_years"]] - 1)))
N_reg <- (v0[["rw_n_gem"]] + v0[["rw_n_ox"]] + v0[["rw_n_gp"]] + v0[["rw_n_cap"]] + v0[["rw_n_erl"]]) / v0[["rw_years"]]
Npop_reg <- N_reg * annuity; Npop_upper <- v0[["pop_incident"]] * v0[["pop_advanced"]] * v0[["pop_chemo"]] * annuity
evpi_row <- function(lam) { NB <- lam * Q - C; po <- tabulate(max.col(NB, ties.method = "first"), length(ST)) / N; en <- colMeans(NB); ev <- (mean(apply(NB, 1, max)) - max(en)) / fx
  list(po = po, best = which.max(en), ev = ev) }
ceac <- do.call(rbind, lapply(mult, function(k) { e <- evpi_row(k * gdp * fx)
  d <- data.frame(gdp_multiple = k, usd = k * gdp); for (j in seq_along(ST)) d[[paste0("P_", ST[j])]] <- e$po[j]
  d$ceaf <- SNAME[[ST[e$best]]]; d$ceaf_prob <- e$po[e$best]; d$evpi_patient_usd <- e$ev; d$evpi_pop_registry_usd <- e$ev * Npop_reg; d$evpi_pop_upper_usd <- e$ev * Npop_upper; d }))
wcsv(ceac, "psa_ceac_ceaf.csv")
at_thr <- do.call(rbind, lapply(seq_len(nrow(THR)), function(i) { e <- evpi_row(THR$usd[i] * fx)
  d <- data.frame(threshold = THR$label[i], usd = THR$usd[i]); for (j in seq_along(ST)) d[[paste0("P_", ST[j])]] <- e$po[j]
  d$optimal_expected <- SNAME[[ST[e$best]]]; d$evpi_patient_usd <- e$ev; d$evpi_pop_registry_usd <- e$ev * Npop_reg; d$evpi_pop_upper_usd <- e$ev * Npop_upper; d }))
wcsv(at_thr, "psa_at_thresholds.csv")
# ---- Appendix variant S3: day hospital, one case per administration day; deterministic + PSA on the same draws (R01A draws rescaled to the day tariff) ----
v_s3 <- S3V(); b3 <- run_model(v_s3); x3 <- xs(b3)
inc3 <- b3$incremental; inc3$icer_usd <- inc3$icer / fx; inc3$icer_vs_gem_usd <- inc3$icer_vs_gem / fx
inc3$dominated_by <- NA
for (i in which(inc3$status == "dominated")) { s <- inc3$key[i]; d <- ST[sapply(ST, function(o) o != s && x3[[paste0("cost_", o)]] <= x3[[paste0("cost_", s)]] && x3[[paste0("qaly_", o)]] >= x3[[paste0("qaly_", s)]])]
  inc3$dominated_by[i] <- paste(SNAME[d], collapse = ", ") }
wcsv(inc3, "base_incremental_case_rule2.csv")
wcsv(data.frame(strategy = unname(SNAME[ST]), kzg_cases_undisc = sapply(ST, function(k) b3$res[[k]]$courses_undisc)), "base_cases_case_rule2.csv")
R3 <- do.call(rbind, parallel::mclapply(seq_len(N), function(i) { v <- v_s3; for (p in names(S)) v[[p]] <- S[[p]][i]; v[["c_case_r01a"]] <- S[["c_case_r01a"]][i] * v0[["c_r01a_day"]] / v0[["c_case_r01a"]]; r <- run_model(v, FALSE)$res
  c(sapply(r, `[[`, "cost"), sapply(r, `[[`, "qaly")) }, mc.cores = 2))
colnames(R3) <- c(paste0("cost_", ST), paste0("qaly_", ST)); R3 <- as.data.frame(R3)
summ3 <- do.call(rbind, lapply(ST, function(s) data.frame(strategy = SNAME[[s]], t(qq(R3[[paste0("cost_", s)]])), t(qq(R3[[paste0("qaly_", s)]])))))
names(summ3) <- c("strategy", "cost_mean", "cost_lo", "cost_hi", "qaly_mean", "qaly_lo", "qaly_hi"); wcsv(summ3, "psa_summary_case_rule2.csv")
C3 <- as.matrix(R3[, paste0("cost_", ST)]); Q3 <- as.matrix(R3[, paste0("qaly_", ST)])
at3 <- do.call(rbind, lapply(seq_len(nrow(THR)), function(i) { lam <- THR$usd[i] * fx; NB <- lam * Q3 - C3; po <- tabulate(max.col(NB, ties.method = "first"), length(ST)) / N
  d <- data.frame(threshold = THR$label[i], usd = THR$usd[i]); for (j in seq_along(ST)) d[[paste0("P_", ST[j])]] <- po[j]; d$optimal_expected <- SNAME[[ST[which.max(colMeans(NB))]]]; d }))
wcsv(at3, "psa_at_thresholds_case_rule2.csv")
ceac3 <- do.call(rbind, lapply(mult, function(k) { lam <- k * gdp * fx; NB <- lam * Q3 - C3; po <- tabulate(max.col(NB, ties.method = "first"), length(ST)) / N; best <- which.max(colMeans(NB))
  d <- data.frame(gdp_multiple = k); for (j in seq_along(ST)) d[[paste0("P_", ST[j])]] <- po[j]; d$ceaf <- SNAME[[ST[best]]]; d$ceaf_prob <- po[best]; d }))
wcsv(ceac3, "psa_ceac_ceaf_case_rule2.csv")
writeLines(sprintf("N=%d seed=%d run %.1f s; registry patients/yr=%.3f; Npop_reg=%.2f; Npop_upper=%.2f", N, v0[["psa_seed"]], as.numeric(difftime(Sys.time(), t0, units = "secs")), N_reg, Npop_reg, Npop_upper), file.path(OUT, "psa_log.txt"))

# ===== 6. BUDGET IMPACT (ISPOR 2014): EROP regimen mix, five strategies =====
H <- v0[["decision_years"]]
profile <- function(v, s) { v[["disc_cost"]] <- 0; v[["disc_qaly"]] <- 0; w <- run_strategy(v, s, TRUE)$weekly
  yr <- pmin(ceiling(w$week * v[["cycle_days"]] / v[["days_per_year"]]), H); ag <- function(x) as.numeric(tapply(x, factor(yr, levels = 1:H), sum))
  data.frame(year = 1:H, cost = ag(w$cost), chemo = ag(w$chemo), oral = ag(w$oral_drug), qaly = ag(w$qaly), ly = ag(w$ly)) }
calendar <- function(prof, n) sapply(1:H, function(y) sum(sapply(1:y, function(t) n[t] * prof[y - t + 1])))
rw <- c(GEM = v0[["rw_n_gem"]], CAP = v0[["rw_n_cap"]], OX = v0[["rw_n_ox"]], GP = v0[["rw_n_gp"]], ERL = v0[["rw_n_erl"]]); Nyr <- sum(rw) / v0[["rw_years"]]; sh <- rw / sum(rw)
mixes <- list("A. Current practice (EROP 2016-2023 mix)" = sh,
  "B. GP to GEM and GEMOX to GEM-CAP" = c(GEM = sh[["GEM"]] + sh[["GP"]], CAP = sh[["CAP"]] + sh[["OX"]], OX = 0, GP = 0, ERL = sh[["ERL"]]),
  "C. GP to GEM only" = c(GEM = sh[["GEM"]] + sh[["GP"]], CAP = sh[["CAP"]], OX = sh[["OX"]], GP = 0, ERL = sh[["ERL"]]),
  "D. GEMOX to GEM-CAP only" = c(GEM = sh[["GEM"]], CAP = sh[["CAP"]] + sh[["OX"]], OX = 0, GP = sh[["GP"]], ERL = sh[["ERL"]]))
bia_run <- function(v, mixes, Nyr) { P <- lapply(ST, function(s) profile(v, s)); names(P) <- ST
  do.call(rbind, lapply(names(mixes), function(w) { m <- mixes[[w]]; n <- rep(Nyr, H)
    tot <- function(k) Reduce(`+`, lapply(ST, function(s) calendar(P[[s]][[k]], n * m[[s]])))
    data.frame(world = w, year = 1:H, patients = n, cost = tot("cost"), chemo_tariff = tot("chemo"), oral_drugs = tot("oral"), qaly = tot("qaly"), ly = tot("ly")) })) }
BI <- bia_run(v0, mixes, Nyr); wcsv(BI, "bia_worlds.csv")
A <- BI[BI$world == names(mixes)[1], ]
NBt <- do.call(rbind, lapply(names(mixes)[-1], function(w) { X <- BI[BI$world == w, ]
  data.frame(comparison = paste(substr(w, 1, 1), "vs A"), world = w, year = X$year, net_kzt = X$cost - A$cost, cum_net_kzt = cumsum(X$cost - A$cost), qaly_change = X$qaly - A$qaly, ly_change = X$ly - A$ly) }))
wcsv(NBt, "bia_net_by_year.csv")
bsum_of <- function(BI) { b <- do.call(rbind, lapply(names(mixes), function(w) { X <- BI[BI$world == w, ]; data.frame(world = w, cum5_cost_kzt = sum(X$cost), cum5_qaly = sum(X$qaly), cum5_ly = sum(X$ly)) }))
  b$net_vs_A_kzt <- b$cum5_cost_kzt - b$cum5_cost_kzt[1]; b$net_vs_A_usd <- b$net_vs_A_kzt / fx; b$qaly_vs_A <- b$cum5_qaly - b$cum5_qaly[1]
  b$qaly_equiv_of_budget_change <- -b$net_vs_A_kzt / lam0; b$net_health_benefit_vs_A <- b$qaly_vs_A + b$qaly_equiv_of_budget_change; b }
bsum <- bsum_of(BI); bsum$annual_patients <- Nyr; wcsv(bsum, "bia_summary.csv")
wcsv(data.frame(strategy = unname(SNAME[names(rw)]), n_registry = rw, share = sh, annual = rw / v0[["rw_years"]]), "bia_realworld_mix.csv")
bscen <- function(label, v, Nn = Nyr) { b <- bsum_of(bia_run(v, mixes, Nn)); data.frame(scenario = label, world = b$world, net_vs_A_kzt = b$net_vs_A_kzt, qaly_vs_A = b$qaly_vs_A, net_health_benefit_vs_A = b$net_health_benefit_vs_A) }
BS <- rbind(bscen("Base", v0), bscen("Annual patients x2 (registry under-capture)", v0, 2 * Nyr),
            bscen("Pre-reform payment (G01C inpatient, drug inside)", PRE()),
            bscen("Day-hospital R01A case", mod(c_case_r01a = v0[["c_r01a_day"]])),
            bscen("Day hospital, one case per administration day (S3)", S3V()),
            bscen("Cases per patient = registry hospitalisations (S5a)", v_reg),
            bscen("Time on treatment from trials (S5b)", VTOT),
            bscen("Time on treatment from trials, GEM-CAP and GEM-ERL proportional (S5b2)", VTOT2),
            bscen("GEMOX KP RK option (a), every 4 weeks (S5c)", VQ4))
BS <- BS[BS$world != names(mixes)[1], ]; wcsv(BS, "bia_scenarios.csv")
idx <- seq_len(min(1000, N))
PB <- do.call(rbind, parallel::mclapply(idx, function(i) { v <- v0; for (p in names(S)) v[[p]] <- S[[p]][i]; b <- bsum_of(bia_run(v, mixes, Nyr))
  c(setNames(b$net_vs_A_kzt[-1], paste0("dC_", c("B", "C", "D"))), setNames(b$qaly_vs_A[-1], paste0("dQ_", c("B", "C", "D")))) }, mc.cores = 2))
bpsa <- do.call(rbind, lapply(c("B", "C", "D"), function(w) data.frame(world = w, net_mean = mean(PB[, paste0("dC_", w)]), net_lo = quantile(PB[, paste0("dC_", w)], .025), net_hi = quantile(PB[, paste0("dC_", w)], .975),
  P_saving = mean(PB[, paste0("dC_", w)] < 0), qaly_mean = mean(PB[, paste0("dQ_", w)]), qaly_lo = quantile(PB[, paste0("dQ_", w)], .025), qaly_hi = quantile(PB[, paste0("dQ_", w)], .975),
  P_qaly_gain = mean(PB[, paste0("dQ_", w)] > 0), P_nhb_pos = mean(PB[, paste0("dQ_", w)] - PB[, paste0("dC_", w)] / lam0 > 0), n_iter = length(idx), row.names = NULL)))
wcsv(bpsa, "bia_psa.csv")

# ===== 7. VALIDATION against the registry =====
mix_os <- function(v, w) { tr <- lapply(ST, function(s) run_strategy(v, s)$trace); Reduce(`+`, lapply(seq_along(ST), function(j) w[[ST[j]]] * tr[[j]]$OS)) }
trG <- base$res$GEM$trace; tm <- trG$t_months; yrs <- tm / (v0[["days_per_year"]] / v0[["days_per_month"]])
os_mix <- mix_os(v0, sh); vrw <- mod(baseline_hr_scale_os = hr_rw, baseline_hr_scale_pfs = hr_rw); os_mix_rw <- mix_os(vrw, sh)
at5 <- function(S) approx(yrs, S, xout = 5)$y
val <- data.frame(source = c("Model GEM (base case)", "Model current-practice mix (base case)", "Model current-practice mix (S10 real-world survival)", "Registry: non-resected hospitalised (Sci Rep 2026)", "Registry: all incident cases (Cancers 2025)"),
  median_os_years = c(med(trG$OS, yrs), med(os_mix, yrs), med(os_mix_rw, yrs), v0[["reg_median_os_years"]], v0[["reg_median_os_months_cancers"]] / 12),
  os_5y = c(at5(trG$OS), at5(os_mix), at5(os_mix_rw), v0[["reg_os5y"]], v0[["reg_os5y_cancers"]]))
wcsv(val, "validation_registry.csv")
vS10 <- mod(baseline_hr_scale_os = hr_rw, baseline_hr_scale_pfs = hr_rw)
wcsv(data.frame(strategy = unname(SNAME[ST]), model_base = sapply(ST, function(k) base$res[[k]]$courses_undisc),
  model_S10 = sapply(ST, function(k) run_strategy(vS10, k, FALSE)$courses_undisc),
  model_tot_trial = sapply(ST, function(k) run_strategy(VTOT, k, FALSE)$courses_undisc),
  registry = sapply(ST, function(k) v0[[paste0("reg_hosp_", k)]])), "validation_cases.csv")   # M1c: KZG cases (undiscounted) per patient vs registry chemotherapy hospitalisations per starter
sf <- read.csv(file.path(dirname(MODEL_DIR), "data/S_table_survival_fits_v1.0.1.csv")); km <- sf[sf$curve == "CUN_OS_GEM", ][1, ]; kmp <- sf[sf$curve == "CUN_PFS_GEM", ][1, ]
s_at <- function(S, m) approx(tm, S, xout = m)$y
wcsv(data.frame(item = c("GEM OS median, months", "GEM OS at 12 months", "GEM PFS median, months", "GEM PFS at 12 months"),
  model = c(med(trG$OS, tm), s_at(trG$OS, 12), med(trG$PFS, tm), s_at(trG$PFS, 12)),
  cunningham_km = c(km$KM_median, km$KM_S12, kmp$KM_median, kmp$KM_S12)), "validation_trial.csv")   # m12
wcsv(data.frame(t_months = tm, years = yrs, GEM = trG$OS, mix = os_mix, mix_realworld = os_mix_rw), "validation_curves.csv")
cat("done\n")
