# Partitioned survival model (progression-free, progressed, dead) for the gemcitabine tier of KP RK-2023, Kazakhstan.
# Version 4: five strategies — GEM, GEM-CAP, GEMOX, GP (gemcitabine + cisplatin), GEM-ERL. Base R only. All numbers come from inputs.csv.
# v4 changes are additive: GP strategy, cisplatin dosing, optional baseline HR scaling (real-world survival scenario).
# With the v3 inputs file the four v3 strategies reproduce v3 exactly (src/techver_v4.R).
# Time in weeks (cycle = cycle_days); survival curves fitted in months (flexsurv parameterisations).
# GEM, GEM-CAP and GEM-ERL code is unchanged from v1.0.1 (verified by reproducing the published base case to the tenge).

MODEL_DIR <- if (exists("MODEL_DIR")) MODEL_DIR else "./model"
read_inputs <- function(path = file.path(MODEL_DIR, "inputs.csv")) {
  d <- read.csv(path, stringsAsFactors = FALSE)
  v <- suppressWarnings(as.numeric(d$value)); names(v) <- d$parameter
  list(v = v, table = d)
}

# ---------------- survival functions ----------------
S_gengamma <- function(t, mu, sigma, Q) {
  t <- pmax(t, 1e-9); w <- (log(t) - mu) / sigma
  if (abs(Q) < 1e-5) return(pnorm(w, lower.tail = FALSE))
  u <- exp(Q * w) / Q^2
  if (Q > 0) pgamma(u, shape = 1 / Q^2, lower.tail = FALSE) else pgamma(u, shape = 1 / Q^2)
}
S_dist <- function(t, v, end, code) {
  p <- function(n) v[[paste0(end, "_", n)]]
  switch(as.character(code),
    "1" = S_gengamma(t, p("gengamma_mu"), p("gengamma_sigma"), p("gengamma_Q")),
    "2" = pgamma(pmax(t, 1e-9), shape = p("gamma_shape"), rate = p("gamma_rate"), lower.tail = FALSE),
    "3" = plnorm(pmax(t, 1e-9), meanlog = p("lognormal_meanlog"), sdlog = p("lognormal_sdlog"), lower.tail = FALSE),
    "4" = exp(-(pmax(t, 1e-9) / p("weibull_scale"))^p("weibull_shape")),
    stop("unknown distribution code"))
}

# ---------------- background mortality ----------------
bg_survival <- function(v, t_years) {
  yr <- v[["lifetable_year"]]; a0 <- v[["start_age"]]; pm <- v[["prop_male"]]
  groups <- c("00-01","01-04","05-09","10-14","15-19","20-24","25-29","30-34","35-39","40-44","45-49","50-54","55-59","60-64","65-69","70-74","75-79","80-84","85PLUS")
  lower  <- c(0, 1, seq(5, 85, by = 5))
  mx_at <- function(sex, age) v[[paste0("mx_", yr, "_", sex, "_", groups[findInterval(age, lower)])]]
  S_sex <- function(sex) {
    grid <- seq(0, max(t_years), by = 1 / 365.25)
    h <- sapply(a0 + grid, function(a) mx_at(sex, a))
    H <- c(0, cumsum(h[-length(h)] * diff(grid)))
    exp(-approx(grid, H, xout = t_years, rule = 2)$y)
  }
  pm * S_sex("M") + (1 - pm) * S_sex("F")
}
.bg_cache <- new.env()
bg_cached <- function(v, t_years) {
  yr <- v[["lifetable_year"]]
  key <- paste(yr, v[["start_age"]], v[["prop_male"]], length(t_years), max(t_years), sum(v[grepl(paste0("^mx_", yr, "_"), names(v))]), sep = "|")
  if (is.null(.bg_cache[[key]])) .bg_cache[[key]] <- bg_survival(v, t_years)
  .bg_cache[[key]]
}

# ---------------- dosing and unit costs ----------------
gem_dose_cost <- function(v) {
  mg <- v[["gem_mg_m2"]] * v[["bsa"]] * v[["rdi"]]
  if (v[["vial_wastage"]] == 1) {
    best <- Inf
    for (n1 in 0:6) for (n2 in 0:10) if (n1 * 1000 + n2 * 200 >= mg - 1e-9) best <- min(best, n1 * v[["price_gem1000"]] + n2 * v[["price_gem200"]])
    best
  } else mg * min(v[["price_gem1000"]] / 1000, v[["price_gem200"]] / 200)
}
ox_dose_cost <- function(v) {                      # oxaliplatin 50-mg vials only (the vial size with an extracted ceiling price)
  mg <- v[["ox_mg_m2"]] * v[["bsa"]] * v[["rdi"]]
  if (v[["vial_wastage"]] == 1) ceiling(mg / 50 - 1e-9) * v[["price_ox50"]] else mg * v[["price_ox50"]] / 50
}
cis_dose_cost <- function(v) {                     # cisplatin: cheapest combination of 50-mg and 20-mg vials (ceiling prices)
  mg <- v[["cis_mg_m2"]] * v[["bsa"]] * v[["rdi"]]
  if (v[["vial_wastage"]] == 1) {
    best <- Inf
    for (n1 in 0:4) for (n2 in 0:6) if (n1 * 50 + n2 * 20 >= mg - 1e-9) best <- min(best, n1 * v[["price_cis50"]] + n2 * v[["price_cis20"]])
    best
  } else mg * min(v[["price_cis50"]] / 50, v[["price_cis20"]] / 20)
}
gp_weeks <- function(v, n) as.numeric(((seq_len(n) - 1) %% v[["gp_cycle_weeks"]]) < 2)        # GP: gemcitabine + cisplatin d1 and d8, every gp_cycle_weeks
gp_course_starts <- function(v, n) as.numeric(((seq_len(n) - 1) %% v[["gp_cycle_weeks"]]) == 0)
opt <- function(v, nm, default) if (nm %in% names(v) && !is.na(v[[nm]])) v[[nm]] else default
cap_tabs_per_dose <- function(v) max(1, round(v[["cap_mg_m2_bid"]] * v[["bsa"]] / 500))
gem_weeks <- function(v, n, induction = TRUE) {
  w <- seq_len(n); ind <- v[["gem_induction_weeks"]]; cyc <- v[["gem_cycle_weeks"]]
  if (induction) ifelse(w <= ind - 1, 1, ifelse(w == ind, 0, as.numeric(((w - ind - 1) %% cyc) < cyc - 1)))
  else as.numeric(((w - 1) %% cyc) < cyc - 1)
}
gem_cycle_starts <- function(v, n, induction = TRUE) {
  w <- seq_len(n); ind <- v[["gem_induction_weeks"]]; cyc <- v[["gem_cycle_weeks"]]
  if (induction) as.numeric(w == 1 | (w > ind & ((w - ind - 1) %% cyc) == 0)) else as.numeric(((w - 1) %% cyc) == 0)
}
cap_weeks <- function(v, n) { w <- seq_len(n); cyc <- v[["gem_cycle_weeks"]]; as.numeric(((w - 1) %% cyc) < v[["cap_days_on"]] / 7) }
ox_weeks <- function(v, n) as.numeric(((seq_len(n) - 1) %% v[["ox_cycle_weeks"]]) == 0)   # GEMOX: gemcitabine d1 + oxaliplatin d2, every ox_cycle_weeks

SNAME <- c(GEM = "GEM", CAP = "GEM-CAP", OX = "GEMOX", GP = "GP", ERL = "GEM-ERL")
AE_KEY <- c(GEM = "gem", ERL = "erl", CAP = "cap", OX = "ox", GP = "gp")
AES <- c("neut", "fatig", "diarr", "rash", "hfs", "neuro", "nv", "thromb", "anaem")   # DV-49: an AE absent from inputs counts 0 (v4: no hfs; v3 inputs: no nv/thromb/anaem)

# ---------------- one strategy ----------------
run_strategy <- function(v, strategy, keep_trace = TRUE) {
  cd <- v[["cycle_days"]]; dpy <- v[["days_per_year"]]; dpm <- v[["days_per_month"]]
  n <- round(v[["horizon_years"]] * dpy / cd)
  tw <- 0:n; tm <- tw * cd / dpm; ty <- tw * cd / dpy
  hr_cap_os <- if (v[["sw_cap_meta"]] == 1) v[["hr_os_cap_meta"]] else v[["hr_os_cap"]]
  hr_os  <- switch(strategy, GEM = 1, ERL = v[["hr_os_erl"]],  CAP = hr_cap_os,          OX = v[["hr_os_ox"]],  GP = v[["hr_os_gp"]])
  hr_pfs <- switch(strategy, GEM = 1, ERL = v[["hr_pfs_erl"]], CAP = v[["hr_pfs_cap"]], OX = v[["hr_pfs_ox"]], GP = v[["hr_pfs_gp"]])
  hr_os <- hr_os * opt(v, "baseline_hr_scale_os", 1); hr_pfs <- hr_pfs * opt(v, "baseline_hr_scale_pfs", 1)   # real-world survival scenario (1 = off)
  if (v[["sw_own_arm"]] == 1 && strategy %in% c("ERL", "CAP")) {
    key <- tolower(strategy)
    S_os  <- S_gengamma(tm, v[[paste0("own_os_", key, "_gengamma_mu")]],  v[[paste0("own_os_", key, "_gengamma_sigma")]],  v[[paste0("own_os_", key, "_gengamma_Q")]])
    S_pfs <- S_gengamma(tm, v[[paste0("own_pfs_", key, "_gengamma_mu")]], v[[paste0("own_pfs_", key, "_gengamma_sigma")]], v[[paste0("own_pfs_", key, "_gengamma_Q")]])
  } else {
    S_os  <- S_dist(tm, v, "os",  v[["dist_os"]])^hr_os
    S_pfs <- S_dist(tm, v, "pfs", v[["dist_pfs"]])^hr_pfs
  }
  S_os[1] <- 1; S_pfs[1] <- 1
  if (v[["background_mortality"]] == 1) {
    bg <- bg_cached(v, ty); cbg <- ifelse(bg[-length(bg)] > 0, bg[-1] / pmax(bg[-length(bg)], 1e-300), 0)
    cos <- pmin(S_os[-1] / pmax(S_os[-length(S_os)], 1e-300), cbg)
    cpf <- pmin(S_pfs[-1] / pmax(S_pfs[-length(S_pfs)], 1e-300), cbg)
    S_os <- c(1, cumprod(cos)); S_pfs <- c(1, cumprod(cpf))
  }
  S_pfs <- pmin(S_pfs, S_os)
  PF <- S_pfs; PD <- S_os - S_pfs; D <- 1 - S_os
  occ <- function(x) if (v[["half_cycle"]] == 1) (x[-1] + x[-length(x)]) / 2 else x[-1]
  PFo <- occ(PF); PDo <- occ(PD); PF0 <- PF[-length(PF)]
  df_c <- (1 + v[["disc_cost"]])^-(((1:n) - 0.5) * cd / dpy); df_q <- (1 + v[["disc_qaly"]])^-(((1:n) - 0.5) * cd / dpy)
  df_c0 <- (1 + v[["disc_cost"]])^-(((1:n) - 1) * cd / dpy)
  # ---- treatment costs (given to patients alive and progression-free at the start of the week) ----
  if (strategy == "OX" && opt(v, "ox_schedule", 2) == 1) {        # DV-53: KP RK option (a) GEM 1500 + oxaliplatin 85 mg/m2 d1 and d8 every 4 weeks; one admission per cycle
    w <- seq_len(n); cyc <- v[["ox_a_cycle_weeks"]]
    gw <- as.numeric(((w - 1) %% cyc) < 2); gs <- as.numeric(((w - 1) %% cyc) == 0) * v[["ox_kzg_per_course"]]
    va <- v; va[["gem_mg_m2"]] <- v[["ox_a_gem_mg_m2"]]; va[["ox_mg_m2"]] <- v[["ox_a_ox_mg_m2"]]
    gem_drug <- gw * (gem_dose_cost(va) + ox_dose_cost(va))
  } else if (strategy == "OX") {
    gw <- ox_weeks(v, n); gs <- gw * v[["ox_kzg_per_course"]]
    gem_drug <- gw * (gem_dose_cost(v) + ox_dose_cost(v))
  } else if (strategy == "GP") {
    gw <- gp_weeks(v, n); gs <- gp_course_starts(v, n) * v[["gp_kzg_per_course"]]
    gem_drug <- gw * (gem_dose_cost(v) + cis_dose_cost(v))
  } else {
    induction <- strategy %in% c("GEM", "ERL")
    gw <- gem_weeks(v, n, induction); gs <- gem_cycle_starts(v, n, induction)
    if (induction) gs <- gs + (opt(v, "gem_induction_cases", 1) - 1) * as.numeric(seq_len(n) == floor(v[["gem_induction_weeks"]] / 2) + 1)   # 2nd case of the 8-week induction at week 5 (1 = v3/TECH-VER)
    gem_drug <- gw * gem_dose_cost(v)
    gs <- gs * opt(v, paste0("kzg_per_cycle_", strategy), 1)       # DV-52: KZG cases per cycle (DSA 0.5-2; 1 = one admission per cycle)
  }
  gs1 <- gs                                                        # rule-1 cycle starts (used for oral-drug dispensing cases)
  if (opt(v, "case_rule", 1) == 2) gs <- gw                      # one case per administration day (GEMOX d1-d2 = one admission)
  gs <- gs * opt(v, paste0("case_mult_", strategy), 1)             # registry hospitalisations scenario (1 = off)
  ca <- v[["costing_approach"]]
  oral_case <- if (strategy %in% c("CAP", "ERL")) gs1 * opt(v, "oral_dispense_cases", 0) * opt(v, "c_r01a_day", 0) else 0   # extra day-hospital R01A case per cycle to dispense tablets (DSA; 0 = off)
  gem_component <- if (ca == 1) gs * opt(v, "c_kzg_g01c_case", v[["c_kzg_g01c_day"]]) + oral_case else if (ca == 2) gem_drug else gs * v[["c_case_r01a"]] + gem_drug + oral_case
  # costing_approach: 1 = G01C case, drug inside (pre-July 2026; c_kzg_g01c_case, default day tariff); 2 = drugs only (v3 approach B); 3 = R01A case (c_case_r01a) + IV drugs at official scheme cost (from 01.07.2026)
  erl <- if (strategy == "ERL") rep(7 * v[["price_erl100"]] * v[["erl_mg_day"]] / 100 * v[["rdi"]], n) else rep(0, n)
  if (strategy == "ERL" && v[["sw_rash_guided"]] == 1) erl <- erl * ifelse(seq_len(n) > v[["rash_check_week"]], 1 - v[["p_no_rash"]], 1)
  cap <- if (strategy == "CAP") cap_weeks(v, n) * cap_tabs_per_dose(v) * 2 * 7 * v[["price_cap500"]] * v[["rdi"]] else rep(0, n)
  cbc <- gw * v[["n_cbc_per_gem_dose"]] * v[["c_cbc"]]
  # DV-51: time on treatment. Treatment stops at progression or at the cap (days; 0 = no cap); the final week is weighted by the fraction before the cap
  cap_d <- opt(v, paste0("tot_cap_days_", strategy), opt(v, "tot_cap_days", 0))
  on <- if (cap_d > 0) pmin(pmax(cap_d - (seq_len(n) - 1) * cd, 0), cd) / cd else rep(1, n)
  PFt <- PF0 * on
  c_tx_gem <- gem_component * PFt; c_tx_oral <- (erl + cap) * PFt; c_cbc <- cbc * PFt
  mon_week <- (v[["n_biochem_per_cycle"]] * v[["c_biochem"]] + v[["n_onc_per_cycle"]] * v[["c_oncologist"]] + v[["n_ca199_per_cycle"]] * v[["c_ca199"]]) / v[["gem_cycle_weeks"]] +
              (v[["c_ct_chest"]] + v[["c_ct_abd"]]) / v[["ct_interval_weeks"]]
  c_mon <- mon_week * PFo
  c_pd <- (v[["pd_mobile_visits_week"]] * v[["c_pall_mobile"]] + v[["pd_onc_visits_week"]] * v[["c_oncologist"]]) * PDo
  deaths <- -diff(S_os); pf_exit <- -diff(PF)
  death_in_pf <- deaths * ifelse(S_os[-length(S_os)] > 0, PF0 / S_os[-length(S_os)], 0)
  progressions <- if (v[["prog_rule"]] == 1) pf_exit else pmax(pf_exit - death_in_pf, 0)
  c_2l <- progressions * v[["p_second_line"]] * v[["n_kzg_second_line"]] * opt(v, "c_2l_course", v[["c_kzg_g01c_day"]])
  c_term <- deaths * v[["terminal_beddays"]] * v[["c_pall_bedday"]]
  sk <- AE_KEY[[strategy]]
  p_ae <- sapply(AES, function(a) { nm <- paste0("p_", a, "_", sk); if (nm %in% names(v)) v[[nm]] else 0 })
  c_ae <- sum(p_ae) * v[["ae_cost_per_event"]]
  q_ae <- sum(p_ae * sapply(AES, function(a) opt(v, paste0("du_", a), 0))) * v[["ae_duration_days"]] / dpy
  yr_c <- cd / dpy
  u_pf <- v[["u_pf"]] + if (strategy == "ERL") v[["u_decrement_erl_ontx"]] else 0
  ly <- (PFo + PDo) * yr_c; q <- (PFo * u_pf + PDo * v[["u_pd"]]) * yr_c
  cost_parts <- c(gem_or_kzg = sum(c_tx_gem * df_c0), oral_drug = sum(c_tx_oral * df_c0), cbc = sum(c_cbc * df_c0), monitoring = sum(c_mon * df_c),
                  pd_care = sum(c_pd * df_c), second_line = sum(c_2l * df_c), terminal = sum(c_term * df_c), ae = c_ae)
  res <- list(strategy = strategy, n_cycles = n, cost = sum(cost_parts), cost_parts = cost_parts, qaly = sum(q * df_q) + q_ae, ly = sum(ly * df_q),
    qaly_undisc = sum(q) + q_ae, ly_undisc = sum(ly), pf_years_undisc = sum(PFo) * yr_c, pd_years_undisc = sum(PDo) * yr_c, q_ae = q_ae,
    courses_undisc = sum(gs * PFt), tot_days_undisc = sum(PFt) * cd)
  if (keep_trace) {
    res$trace <- data.frame(week = tw, t_months = tm, PF = PF, PD = PD, Dead = D, OS = S_os, PFS = S_pfs)
    res$weekly <- data.frame(week = 1:n, cost = c_tx_gem + c_tx_oral + c_cbc + c_mon + c_pd + c_2l + c_term + c(c_ae, rep(0, n - 1)),
      erlotinib = erl * PFt, oral_drug = c_tx_oral, chemo = c_tx_gem, qaly = q + c(q_ae, rep(0, n - 1)), ly = ly, alive_start = S_os[-length(S_os)])
  }
  res
}

STRATS <- c(GEM = "GEM", CAP = "CAP", OX = "OX", GP = "GP", ERL = "ERL")
run_model <- function(v, keep_trace = TRUE, st = STRATS) {
  out <- lapply(st, function(s) run_strategy(v, s, keep_trace)); names(out) <- names(st)
  tab <- data.frame(strategy = unname(SNAME[st]), key = names(st), cost = sapply(out, `[[`, "cost"), qaly = sapply(out, `[[`, "qaly"), ly = sapply(out, `[[`, "ly"))
  list(res = out, summary = tab, incremental = incremental(tab))
}
incremental <- function(tab) {
  t <- tab[order(tab$cost), ]; t$status <- "on frontier"; t$icer <- NA; t$ref <- NA
  dom <- sapply(seq_len(nrow(t)), function(i) any(t$cost[-i] <= t$cost[i] & t$qaly[-i] >= t$qaly[i] & (t$cost[-i] < t$cost[i] | t$qaly[-i] > t$qaly[i])))
  t$status[dom] <- "dominated"
  repeat {
    ok <- which(t$status == "on frontier"); if (length(ok) < 3) break
    ic <- diff(t$cost[ok]) / diff(t$qaly[ok]); bad <- which(diff(ic) < 0)
    if (!length(bad)) break
    t$status[ok[bad[1] + 1]] <- "extendedly dominated"
  }
  ok <- which(t$status == "on frontier")
  t$icer[ok[-1]] <- diff(t$cost[ok]) / diff(t$qaly[ok]); t$ref[ok[-1]] <- t$strategy[ok[-length(ok)]]
  g <- tab[tab$strategy == "GEM", ]
  t$icer_vs_gem <- ifelse(t$strategy == "GEM", NA, (t$cost - g$cost) / (t$qaly - g$qaly))
  t
}
