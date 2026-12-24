# ============================================================================
# MGWZIGPR - SKRIP FINAL REVISI CAUCHY (R 4.5.1, base R)
# ============================================================================
rm(list = ls())
library(parallel)

# ---------------------------- 0. KONFIGURASI --------------------------------
PSI_MAX     <- 5                                          # phi dalam [0, PSI_MAX]
BW_GRID     <- c(1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 15, 20)  # bandwidth (fixed Gaussian)
BW_GRID_SIM <- c(2, 3, 5, 10)                             # grid lebih kecil untuk simulasi berulang
R_SIM       <- 20                                         # replikasi per skenario
N_CORES     <- max(1, detectCores() - 1)
SEED_DATA   <- 2026

DESAIN <- list(n = 150, beta_g = c(1.5, 0.3, -0.2), gamma_g = c(0, 0.2, -0.1),
               psi = 0.2, target_zero = 0.50, het = 1.0)
SKENARIO <- list(S1_baseline = list(),            S2_n300 = list(n = 300),
                 S3_zero30   = list(target_zero = 0.30), S4_psi05 = list(psi = 0.5),
                 S5_het04    = list(het = 0.4))

# ---------------------------- 1. DGP ----------------------------------------
skala01 <- function(z) (z - min(z)) / (max(z) - min(z))
lin     <- function(X, b) if (ncol(X) == 0) rep(0, nrow(X)) else drop(X %*% b)

# Sampler GP (inversi CDF), PMF = Pers. (gpd_param), phi >= 0
rgp <- function(mu, psi) {
  lam <- mu / (1 + psi * mu); u <- runif(1); y <- 0; cdf <- exp(-lam)
  while (cdf < u && y < 1e5) {
    y <- y + 1
    cdf <- cdf + exp(y * log(lam) + (y - 1) * log1p(psi * y) - lam * (1 + psi * y) - lgamma(y + 1))
  }
  y
}

gen_data <- function(des, seed) {
  set.seed(seed); n <- des$n
  co <- cbind(runif(n, 0, 10), runif(n, 0, 10))
  X  <- matrix(rnorm(4 * n), n, dimnames = list(NULL, paste0("X", 1:4)))
  Xg <- cbind(Intercept = 1, X[, c("X2", "X4")]); Xl <- X[, c("X1", "X3")]
  s  <- skala01(co[, 1]) + skala01(co[, 2])                     # gradien spasial 0..2
  bl <- cbind(X1 = 0.6 + des$het * (s - 1), X3 = -0.2 - des$het * (s - 1))
  gl <- cbind(X1 = des$het * (s - 1),       X3 = -des$het * (s - 1))
  mu <- exp(lin(Xg, des$beta_g) + rowSums(Xl * bl)); lam <- mu / (1 + des$psi * mu)
  e0 <- lin(Xg, des$gamma_g) + rowSums(Xl * gl)
  adj <- uniroot(function(a) { p <- plogis(e0 + a); mean(p + (1 - p) * exp(-lam)) - des$target_zero },
                 c(-15, 15))$root                               # kalibrasi intersep gamma
  gg <- des$gamma_g; gg[1] <- gg[1] + adj; p <- plogis(e0 + adj)
  y  <- vapply(seq_len(n), function(i) if (runif(1) < p[i]) 0 else rgp(mu[i], des$psi), numeric(1))
  list(y = y, Xg = Xg, Xl = Xl, d = as.matrix(dist(co)),
       bg = des$beta_g, gg = gg, bl = bl, gl = gl, phi = des$psi)
}

# ---------------------------- 2. LOG-PELUANG & SCORE ------------------------
# Log-peluang per observasi: Pers. (log_p_zero), (log_p_positive); zi = FALSE -> GP
log_prob <- function(eta_g, eta_b, phi, y, zi = TRUE) {
  mu <- exp(pmin(pmax(eta_b, -30), 30)); lam <- mu / (1 + phi * mu)
  lgp <- y * log(lam) + (y - 1) * log1p(phi * y) - lam * (1 + phi * y) - lgamma(y + 1)
  if (!zi) return(lgp)
  p <- plogis(pmin(pmax(eta_g, -30), 30)); z <- y == 0
  out <- log1p(-p) + lgp
  out[z] <- log(pmax(p[z] + (1 - p[z]) * exp(-lam[z]), 1e-300))
  out
}

# Score per observasi terhadap eta_mu, eta_p, phi: Pers. (score_mu_zero)-(score_phi_positive)
skor <- function(eta_g, eta_b, phi, y, zi = TRUE) {
  lam <- exp(pmin(pmax(eta_b, -30), 30)); den <- 1 + phi * lam
  s_mu  <- y / den - lam * (1 + phi * y) / den^2
  s_phi <- y * (y - 1) / (1 + phi * y) - y * lam / den - lam * (y - lam) / den^2
  if (!zi) return(list(mu = s_mu, p = NULL, phi = s_phi))
  p <- plogis(pmin(pmax(eta_g, -30), 30)); eA <- exp(-lam / den)
  D <- pmax(p + (1 - p) * eA, 1e-300); z <- y == 0
  s_mu[z]  <- -(1 - p[z]) * eA[z] * lam[z] / (den[z]^2 * D[z])
  s_phi[z] <-  (1 - p[z]) * eA[z] * lam[z]^2 / (den[z]^2 * D[z])
  s_p <- -p; s_p[z] <- p[z] * (1 - p[z]) * (1 - eA[z]) / D[z]
  list(mu = s_mu, p = s_p, phi = s_phi)
}

# ---------------------------- 3. BHHH ---------------------------------------
# theta <- theta + a * B^{-1} g, g = sum_j c_j, B = sum_j c_j c_j^T (c_j: kontribusi score obs. j)
# a: backtracking (1, 1/2, 1/4, ...) agar objektif tidak turun; parameter diproyeksikan ke batas.
bhhh_maks <- function(theta, f_ll, f_k, lower, upper, maxit = 20, tol = 1e-8) {
  ll <- f_ll(theta); konv <- FALSE
  for (k in seq_len(maxit)) {
    C <- f_k(theta); g <- colSums(C)
    arah <- tryCatch(solve(crossprod(C) + diag(1e-8, ncol(C)), g), error = function(e) g)
    a <- 1; ok <- FALSE
    for (s in 1:30) {
      baru <- pmin(pmax(theta + a * arah, lower), upper); ll_baru <- f_ll(baru)
      if (is.finite(ll_baru) && ll_baru >= ll) { ok <- TRUE; break }
      a <- a / 2
    }
    if (!ok) { konv <- TRUE; break }                 # tidak ada arah naik lagi
    langkah <- max(abs(baru - theta)); theta <- baru; ll <- ll_baru
    if (langkah < tol) { konv <- TRUE; break }
  }
  list(par = theta, ll = ll, konv = konv)
}

# Objektif lokal berbobot, Pers. (log_likelihood); theta = (beta_l, gamma_l)
lokal_fun <- function(wi, off_g, off_b, Xl, y, phi, zi) {
  pl <- ncol(Xl); ib <- seq_len(pl); ig <- pl + ib
  eb <- function(t) off_b + drop(Xl %*% t[ib])
  eg <- function(t) if (zi) off_g + drop(Xl %*% t[ig]) else NULL
  list(ll = function(t) sum(wi * log_prob(eg(t), eb(t), phi, y, zi)),
       k  = function(t) { s <- skor(eg(t), eb(t), phi, y, zi); wi * cbind(s$mu * Xl, if (zi) s$p * Xl) })
}

# Objektif global, Pers. (obj_global); theta = (beta_g, gamma_g, phi)
global_fun <- function(Xg, lok_g, lok_b, y, zi) {
  pg <- ncol(Xg); ib <- seq_len(pg); ig <- pg + ib
  eb <- function(t) lin(Xg, t[ib]) + lok_b
  eg <- function(t) if (zi) lin(Xg, t[ig]) + lok_g else NULL
  list(ll = function(t) sum(log_prob(eg(t), eb(t), t[length(t)], y, zi)),
       k  = function(t) { s <- skor(eg(t), eb(t), t[length(t)], y, zi)
       cbind(if (pg) s$mu * Xg, if (zi && pg) s$p * Xg, s$phi) })
}

# Algoritma 1 naskah (M = 100); Xl kosong -> GP/ZIGP, Xg kosong -> GWGP/GWZIGP
fit_model <- function(W, Xg, Xl, y, init, zi, max_iter = 100, eps = 1e-6) {
  n <- length(y); pg <- ncol(Xg); pl <- ncol(Xl)
  ke_mat <- function(v) if (is.matrix(v)) v else matrix(v, n, pl, byrow = TRUE)
  bg <- init$bg; gg <- if (zi) init$gg else numeric(0); phi <- init$phi
  bl <- ke_mat(init$bl); gl <- if (zi) ke_mat(init$gl) else matrix(0, n, pl)
  lo <- c(rep(-10, (1 + zi) * pg), 0); up <- c(rep(10, (1 + zi) * pg), PSI_MAX)
  konv <- FALSE
  for (it in seq_len(max_iter)) {
    lama <- c(bg, gg, bl, gl, phi)
    if (pl > 0) {                                       # Tahap 1: BHHH lokal
      off_b <- lin(Xg, bg); off_g <- if (zi) lin(Xg, gg) else NULL
      for (i in seq_len(n)) {
        fl <- lokal_fun(W[i, ], off_g, off_b, Xl, y, phi, zi)
        st <- c(bl[i, ], if (zi) gl[i, ])
        par <- bhhh_maks(st, fl$ll, fl$k, rep(-10, length(st)), rep(10, length(st)))$par
        bl[i, ] <- par[seq_len(pl)]; if (zi) gl[i, ] <- par[pl + seq_len(pl)]
      }
    }
    fgl <- global_fun(Xg, if (zi) rowSums(Xl * gl) else NULL, rowSums(Xl * bl), y, zi)
    r <- bhhh_maks(c(bg, gg, phi), fgl$ll, fgl$k, lo, up, maxit = if (pl > 0) 20 else 500)
    bg <- r$par[seq_len(pg)]; if (zi) gg <- r$par[pg + seq_len(pg)]; phi <- r$par[length(r$par)]
    if (pl == 0) { konv <- r$konv; break }              # model global: selesai
    if (max(abs(c(bg, gg, bl, gl, phi) - lama)) < eps) { konv <- TRUE; break }
  }
  eta_b <- lin(Xg, bg) + rowSums(Xl * bl)
  eta_g <- if (zi) lin(Xg, gg) + rowSums(Xl * gl) else NULL
  list(bg = bg, gg = gg, bl = bl, gl = gl, phi = phi, eta_b = eta_b, eta_g = eta_g, zi = zi,
       loglik = sum(log_prob(eta_g, eta_b, phi, y, zi)), iter = it, konvergen = konv)
}

fit_global <- function(X, y, zi) {
  b0 <- glm.fit(X, y, family = poisson())$coefficients; b0[!is.finite(b0)] <- 0
  best <- NULL
  for (g0 in if (zi) c(-1, 0, 1) else 0) {
    ini <- list(bg = b0, gg = c(g0, rep(0, ncol(X) - 1)), bl = numeric(0), gl = numeric(0), phi = 0.3)
    f <- fit_model(NULL, X, X[, 0, drop = FALSE], y, ini, zi)
    if (is.null(best) || f$loglik > best$loglik) best <- f
  }
  best
}

# ---------------------------- 4. EDF, AICc, BANDWIDTH -----------------------
trace_hat <- function(W, X) {
  tr <- 0
  for (i in seq_len(nrow(W))) {
    A <- crossprod(X, X * W[i, ]) + diag(1e-8, ncol(X))
    tr <- tr + W[i, i] * drop(X[i, ] %*% solve(A, X[i, ]))
  }
  tr
}
# EDF aproksimasi = (1 + zi) * (p_global + tr(S_lokal)) + 1
hitung_edf <- function(W, Xg, Xl, zi) (1 + zi) * (ncol(Xg) + if (ncol(Xl) > 0) trace_hat(W, Xl) else 0) + 1
hitung_ic  <- function(ll, edf, n) {
  aic <- -2 * ll + 2 * edf
  c(LogLik = ll, EDF = edf, AIC = aic,
    AICc = if (n - edf - 1 > 0) aic + 2 * edf * (edf + 1) / (n - edf - 1) else NA_real_)
}

# Pilih h dengan AICc minimum (AICc NA dikeluarkan); batas = h di salah satu ujung grid
pilih_bw <- function(Xg, Xl, y, d, grid, zi, init, eps = 1e-6) {
  grid <- sort(grid, decreasing = TRUE); tab <- NULL; fits <- list(); ini <- init
  for (k in seq_along(grid)) {
    W <- exp(-0.5 * (d / grid[k])^2)
    f <- fit_model(W, Xg, Xl, y, ini, zi, eps = eps)
    tab <- rbind(tab, data.frame(h = grid[k], t(hitung_ic(f$loglik, hitung_edf(W, Xg, Xl, zi), length(y))),
                                 phi = f$phi, Iterasi = f$iter, Konvergen = f$konvergen))
    fits[[k]] <- f; ini <- f
  }
  aicc <- ifelse(is.na(tab$AICc), Inf, tab$AICc)
  k <- if (all(is.infinite(aicc))) which.min(tab$AIC) else which.min(aicc)
  list(fit = fits[[k]], h = grid[k], k = k, tab = tab, batas = k %in% c(1, length(grid)))
}

# ---------------------------- 5. ENAM MODEL ---------------------------------
MODEL <- data.frame(nama = c("GP", "ZIGP", "GWGP", "GWZIGP", "MGWGP", "MGWZIGPR"),
                    tipe = c("global", "global", "gw", "gw", "mgw", "mgw"),
                    zi   = c(FALSE, TRUE, FALSE, TRUE, FALSE, TRUE))
susun <- function(tipe, Xg, Xl) {
  Xf <- cbind(Xg, Xl); X0 <- Xf[, 0, drop = FALSE]
  switch(tipe, global = list(g = Xf, l = X0), gw = list(g = X0, l = Xf), mgw = list(g = Xg, l = Xl))
}
# Nilai awal dari model global (kolom: global dulu, lalu lokal)
init_dari <- function(fg, tipe, pg) {
  p <- length(fg$bg); ig <- switch(tipe, global = seq_len(p), gw = integer(0), mgw = seq_len(pg))
  il <- setdiff(seq_len(p), ig); gv <- if (length(fg$gg)) fg$gg else rep(0, p)
  list(bg = fg$bg[ig], bl = fg$bg[il], gg = gv[ig], gl = gv[il], phi = max(fg$phi, 0.05))
}
fit_semua <- function(Xg, Xl, y, d, grid) {
  glob <- list(`FALSE` = fit_global(cbind(Xg, Xl), y, FALSE), `TRUE` = fit_global(cbind(Xg, Xl), y, TRUE))
  hasil <- list()
  for (m in seq_len(nrow(MODEL))) {
    nm <- MODEL$nama[m]; tp <- MODEL$tipe[m]; zi <- MODEL$zi[m]; X <- susun(tp, Xg, Xl)
    fg <- glob[[as.character(zi)]]
    if (tp == "global") {
      hasil[[nm]] <- list(fit = fg, h = NA, batas = FALSE, Xg = X$g, Xl = X$l,
                          ic = hitung_ic(fg$loglik, hitung_edf(NULL, X$g, X$l, zi), length(y)))
    } else {
      bw <- pilih_bw(X$g, X$l, y, d, grid, zi, init_dari(fg, tp, ncol(Xg)))
      hasil[[nm]] <- c(bw, list(Xg = X$g, Xl = X$l,
                                ic = unlist(bw$tab[bw$k, c("LogLik", "EDF", "AIC", "AICc")])))
    }
  }
  hasil
}
ringkas <- function(f, y) {
  mu <- exp(pmin(pmax(f$eta_b, -30), 30)); lam <- mu / (1 + f$phi * mu)
  p <- if (f$zi) plogis(f$eta_g) else 0; yhat <- (1 - p) * mu
  c(RMSE = sqrt(mean((y - yhat)^2)), MAE = mean(abs(y - yhat)), FittedZeros = sum(p + (1 - p) * exp(-lam)))
}
judul <- function(x) cat("\n==========", x, "==========\n")
waktu <- function(t0) cat(sprintf("[waktu: %.1f menit]\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ============================================================================
# BAGIAN 1. DATA SIMULASI DAN PERBANDINGAN MODEL
# ============================================================================
t0 <- Sys.time()
dat <- gen_data(DESAIN, SEED_DATA); y <- dat$y; n <- length(y)
judul("RINGKASAN DATA")
cat(sprintf("n = %d | nol = %d (%.1f%%) | mean = %.2f | var = %.2f | VMR = %.2f | intersep gamma (kalibrasi) = %.4f\n",
            n, sum(y == 0), 100 * mean(y == 0), mean(y), var(y), var(y) / mean(y), dat$gg[1]))

hasil <- fit_semua(dat$Xg, dat$Xl, y, dat$d, BW_GRID)
tab_banding <- do.call(rbind, lapply(names(hasil), function(nm) {
  h <- hasil[[nm]]
  data.frame(Model = nm, h = h$h, t(h$ic), phi = h$fit$phi, t(ringkas(h$fit, y)),
             ObservedZeros = sum(y == 0), Konvergen = h$fit$konvergen, BatasGrid = h$batas)
}))
tab_banding$dAICc <- tab_banding$AICc - min(tab_banding$AICc, na.rm = TRUE)
judul("TABEL: PERBANDINGAN MODEL (Tabel 2 naskah)")
print(tab_banding, digits = 4, row.names = FALSE)
if (any(tab_banding$BatasGrid)) cat("PERINGATAN: ada model yang memilih bandwidth di batas grid.\n")
waktu(t0)

# ============================================================================
# BAGIAN 2. SENSITIVITAS BANDWIDTH DAN NILAI AWAL
# ============================================================================
t0 <- Sys.time()
judul("TABEL: SENSITIVITAS BANDWIDTH MGWZIGPR (Tabel 6 naskah)")
print(hasil$MGWZIGPR$tab[order(hasil$MGWZIGPR$tab$h), ], digits = 4, row.names = FALSE)

h_opt <- hasil$MGWZIGPR$h; W_opt <- exp(-0.5 * (dat$d / h_opt)^2); f_utama <- hasil$MGWZIGPR$fit
start <- list("ZIGP"        = init_dari(hasil$ZIGP$fit, "mgw", ncol(dat$Xg)),
              "GP (gamma=0)" = init_dari(hasil$GP$fit,   "mgw", ncol(dat$Xg)),
              "Nilai true"  = list(bg = dat$bg, gg = dat$gg, bl = dat$bl, gl = dat$gl, phi = dat$phi))
vek <- function(f) c(f$bg, f$gg, f$bl, f$gl, f$phi)
tab_start <- do.call(rbind, lapply(names(start), function(s) {
  f <- fit_model(W_opt, dat$Xg, dat$Xl, y, start[[s]], TRUE)
  data.frame(Start = s, LogLik = f$loglik, Iterasi = f$iter, Konvergen = f$konvergen,
             MaxAbsDiffParam = max(abs(vek(f) - vek(f_utama))))
}))
judul(paste0("TABEL: SENSITIVITAS NILAI AWAL (h = ", h_opt, "; selisih terhadap estimasi utama)"))
print(tab_start, digits = 6, row.names = FALSE)
waktu(t0)

# ============================================================================
# BAGIAN 3. VERIFIKASI SCORE (BEDA HINGGA TERPUSAT, h = 1e-5)
# ============================================================================
t0 <- Sys.time()
grad_num <- function(f, t, h = 1e-5)
  sapply(seq_along(t), function(k) { e <- replace(numeric(length(t)), k, h); (f(t + e) - f(t - e)) / (2 * h) })
verif <- function(f, label, foci = c(1, round(n / 2), n)) {
  Xg <- dat$Xg; Xl <- dat$Xl; out <- NULL
  for (i in foci) {
    fl <- lokal_fun(W_opt[i, ], lin(Xg, f$gg), lin(Xg, f$bg), Xl, y, f$phi, TRUE)
    t <- c(f$bl[i, ], f$gl[i, ])
    out <- rbind(out, data.frame(Titik = label, Blok = paste0("Lokal i=", i),
                                 Parameter = c(paste0("beta_", colnames(Xl)), paste0("gamma_", colnames(Xl))),
                                 Analitik = colSums(fl$k(t)), Numerik = grad_num(fl$ll, t)))
  }
  fg <- global_fun(Xg, rowSums(Xl * f$gl), rowSums(Xl * f$bl), y, TRUE); t <- c(f$bg, f$gg, f$phi)
  out <- rbind(out, data.frame(Titik = label, Blok = "Global",
                               Parameter = c(paste0("beta_", colnames(Xg)), paste0("gamma_", colnames(Xg)), "phi"),
                               Analitik = colSums(fg$k(t)), Numerik = grad_num(fg$ll, t)))
  out$AbsDiff <- abs(out$Analitik - out$Numerik)                  # |analitik - numerik|
  out$RelErr  <- out$AbsDiff / pmax(1, abs(out$Numerik))          # |a - n| / max(1, |n|)
  out
}
f_jauh <- f_utama
f_jauh$bg <- f_jauh$bg + 0.3; f_jauh$gg <- f_jauh$gg + 0.3
f_jauh$bl <- f_jauh$bl + 0.3; f_jauh$gl <- f_jauh$gl + 0.3; f_jauh$phi <- 1.5 * f_jauh$phi + 0.1
tab_score <- rbind(verif(f_utama, "Optimum"), verif(f_jauh, "Jauh dari optimum"))
judul("TABEL: VERIFIKASI SCORE ANALITIK (Tabel 7 naskah)")
print(tab_score, digits = 4, row.names = FALSE)
cat(sprintf("Maks AbsDiff = %.2e | Maks RelErr = %.2e\n", max(tab_score$AbsDiff), max(tab_score$RelErr)))
waktu(t0)

# ============================================================================
# BAGIAN 4. RECOVERY PARAMETER (SATU REALISASI)
# ============================================================================
cn <- colnames(dat$Xg)
tab_global <- data.frame(Parameter = c(paste0("beta_", cn), paste0("gamma_", cn), "phi"),
                         True = c(dat$bg, dat$gg, dat$phi), Estimate = c(f_utama$bg, f_utama$gg, f_utama$phi))
tab_global$EstimationError <- tab_global$Estimate - tab_global$True
judul("TABEL: PARAMETER GLOBAL MGWZIGPR (Tabel 3 naskah)")
print(tab_global, digits = 4, row.names = FALSE)

T_lok <- cbind(dat$bl, dat$gl); E_lok <- cbind(f_utama$bl, f_utama$gl)
tab_lokal <- data.frame(Koefisien = c("beta_X1", "beta_X3", "gamma_X1", "gamma_X3"),
                        TrueMin = apply(T_lok, 2, min), TrueMax = apply(T_lok, 2, max),
                        EstMin = apply(E_lok, 2, min), EstMax = apply(E_lok, 2, max),
                        Korelasi = suppressWarnings(diag(cor(T_lok, E_lok))),
                        RMSE = sqrt(colMeans((E_lok - T_lok)^2)))
judul("TABEL: KOEFISIEN LOKAL MGWZIGPR vs FUNGSI SEBENARNYA (Tabel 4 naskah)")
print(tab_lokal, digits = 4, row.names = FALSE)

# ============================================================================
# BAGIAN 5. OUT-OF-SAMPLE 80-20 (semua estimasi & bandwidth hanya dari data latih)
# ============================================================================
t0 <- Sys.time()
set.seed(SEED_DATA + 1)
tr <- sort(sample(n, round(0.8 * n))); te <- setdiff(seq_len(n), tr)
sub <- function(M, idx) M[idx, , drop = FALSE]
hasil_tr <- fit_semua(sub(dat$Xg, tr), sub(dat$Xl, tr), y[tr], dat$d[tr, tr], BW_GRID)

# Prediksi: koefisien lokal di lokasi uji t = argmax sum_j w_tj log P(Y_j) atas data latih,
# parameter global tetap pada estimasi data latih
prediksi <- function(h, Xg_te, Xl_te, D_te) {
  f <- h$fit; zi <- f$zi; pl <- ncol(h$Xl)
  eb <- lin(Xg_te, f$bg); eg <- if (zi) lin(Xg_te, f$gg) else NULL
  if (pl > 0) {
    off_b <- lin(h$Xg_tr, f$bg); off_g <- if (zi) lin(h$Xg_tr, f$gg) else NULL
    st <- c(colMeans(f$bl), if (zi) colMeans(f$gl))
    for (t in seq_len(nrow(Xl_te))) {
      fl <- lokal_fun(exp(-0.5 * (D_te[t, ] / h$h)^2), off_g, off_b, h$Xl, y[tr], f$phi, zi)
      par <- bhhh_maks(st, fl$ll, fl$k, rep(-10, length(st)), rep(10, length(st)))$par
      eb[t] <- eb[t] + sum(Xl_te[t, ] * par[seq_len(pl)])
      if (zi) eg[t] <- eg[t] + sum(Xl_te[t, ] * par[pl + seq_len(pl)])
    }
  }
  list(eta_b = eb, eta_g = eg)
}
tab_oos <- do.call(rbind, lapply(MODEL$nama, function(nm) {
  h <- hasil_tr[[nm]]; X_te <- susun(MODEL$tipe[MODEL$nama == nm], sub(dat$Xg, te), sub(dat$Xl, te))
  h$Xg_tr <- h$Xg
  pr <- prediksi(h, X_te$g, X_te$l, dat$d[te, tr, drop = FALSE])
  mu <- exp(pmin(pmax(pr$eta_b, -30), 30)); p <- if (h$fit$zi) plogis(pr$eta_g) else 0
  data.frame(Model = nm, h_latih = h$h,
             TestPLL = sum(log_prob(pr$eta_g, pr$eta_b, h$fit$phi, y[te], h$fit$zi)),
             TestMAE = mean(abs(y[te] - (1 - p) * mu)))
}))
judul(paste0("TABEL: OUT-OF-SAMPLE (Tabel 5 naskah; latih = ", length(tr), ", uji = ", length(te), ")"))
print(tab_oos, digits = 4, row.names = FALSE)
waktu(t0)

# ============================================================================
# BAGIAN 6. SIMULASI BERULANG (Tabel 8-9 naskah)
# ============================================================================
t0 <- Sys.time()
sim_rep <- function(s, r) {
  des <- modifyList(DESAIN, SKENARIO[[s]])
  dat_s <- gen_data(des, 10000 * match(s, names(SKENARIO)) + r)
  Xf <- cbind(dat_s$Xg, dat_s$Xl); fz <- fit_global(Xf, dat_s$y, TRUE)
  aicc_z <- hitung_ic(fz$loglik, 2 * ncol(Xf) + 1, des$n)["AICc"]
  bw <- tryCatch(pilih_bw(dat_s$Xg, dat_s$Xl, dat_s$y, dat_s$d, BW_GRID_SIM, TRUE,
                          init_dari(fz, "mgw", ncol(dat_s$Xg)), eps = 1e-5), error = function(e) NULL)
  if (is.null(bw)) return(list(s = s, gagal = TRUE))
  f <- bw$fit; T_l <- cbind(dat_s$bl, dat_s$gl); E_l <- cbind(f$bl, f$gl)
  list(s = s, gagal = FALSE, est = c(f$bg, f$gg, f$phi), true = c(dat_s$bg, dat_s$gg, dat_s$phi),
       konv = f$konvergen, batas = bw$batas, lebih_baik = bw$tab$AICc[bw$k] < aicc_z,
       lok_rmse = sqrt(colMeans((E_l - T_l)^2)), lok_cor = suppressWarnings(diag(cor(T_l, E_l))))
}
tugas <- expand.grid(r = seq_len(R_SIM), s = names(SKENARIO), stringsAsFactors = FALSE)
jalan <- function(k) sim_rep(tugas$s[k], tugas$r[k])
if (N_CORES > 1) {
  cl <- makeCluster(N_CORES); clusterExport(cl, ls(globalenv()))
  sim <- parLapply(cl, seq_len(nrow(tugas)), jalan); stopCluster(cl)
} else sim <- lapply(seq_len(nrow(tugas)), jalan)

# Semua replikasi berhasil dipakai, termasuk yang tidak konvergen
for (s in names(SKENARIO)) {
  rs <- Filter(function(x) x$s == s, sim); ok <- Filter(function(x) !x$gagal, rs)
  judul(paste0("TABEL: SIMULASI BERULANG (Tabel 8-9 naskah) - ", s, " (", length(ok), "/", length(rs), " replikasi berhasil)"))
  if (!length(ok)) next
  E <- do.call(rbind, lapply(ok, `[[`, "est")); Tt <- do.call(rbind, lapply(ok, `[[`, "true"))
  print(data.frame(Parameter = c(paste0("beta_", cn), paste0("gamma_", cn), "phi"),
                   MeanTrue = colMeans(Tt), MeanEst = colMeans(E),
                   Bias = colMeans(E - Tt), RMSE = sqrt(colMeans((E - Tt)^2))), digits = 4, row.names = FALSE)
  print(data.frame(Koefisien = c("beta_X1", "beta_X3", "gamma_X1", "gamma_X3"),
                   MeanRMSE = colMeans(do.call(rbind, lapply(ok, `[[`, "lok_rmse"))),
                   MeanKorelasi = colMeans(do.call(rbind, lapply(ok, `[[`, "lok_cor")), na.rm = TRUE)),
        digits = 4, row.names = FALSE)
  cat(sprintf("Konvergen = %.0f%% | h di batas grid (h = 2 atau h = 10) = %.0f%% | AICc MGWZIGPR < AICc ZIGP = %.0f%%\n",
              100 * mean(sapply(ok, `[[`, "konv")), 100 * mean(sapply(ok, `[[`, "batas")),
              100 * mean(sapply(ok, `[[`, "lebih_baik"))))
}
waktu(t0)


# ============================================================================
# BAGIAN 7. GAMBAR NASKAH (Gambar 1: permukaan koefisien lokal; Gambar 2: AICc vs h)
# ============================================================================
set.seed(SEED_DATA); co <- cbind(runif(n, 0, 10), runif(n, 0, 10))   # koordinat sama dengan gen_data
T_lok <- cbind(dat$bl, dat$gl); E_lok <- cbind(f_utama$bl, f_utama$gl)
nm  <- c(expression(beta[1]), expression(beta[3]), expression(gamma[1]), expression(gamma[3]))
pal <- colorRampPalette(c("#FFF5F0", "#FB6A4A", "#67000D"))(100)
tb  <- hasil$MGWZIGPR$tab[order(hasil$MGWZIGPR$tab$h), ]

gambar1 <- function() {
  layout(rbind(matrix(1:8, 2), 9:12), heights = c(1, 1, 0.34))
  par(oma = c(0, 2.2, 0, 0), family = "serif")
  for (k in 1:4) {
    lim <- range(c(T_lok[, k], E_lok[, k]))
    idx <- function(v) pmax(1, pmin(100, round(1 + 99 * (v - lim[1]) / diff(lim))))
    for (r in 1:2) {
      v <- if (r == 1) T_lok[, k] else E_lok[, k]
      par(mar = c(1.6, 1.6, if (r == 1) 1.8 else 0.6, 0.4), mgp = c(1.2, 0.3, 0), tcl = -0.2)
      plot(co, pch = 21, bg = pal[idx(v)], cex = 1, lwd = 0.4, xlim = c(0, 10), ylim = c(0, 10),
           xlab = "", ylab = "", asp = 1, axes = FALSE)
      box(); axis(1, at = c(0, 5, 10), cex.axis = 0.9); axis(2, at = c(0, 5, 10), cex.axis = 0.9, las = 1)
      if (r == 1) mtext(nm[k], side = 3, line = 0.3, cex = 1.1)
      if (k == 1) mtext(if (r == 1) "True" else "Estimated", side = 2, line = 1.6, cex = 0.9)
    }
  }
  for (k in 1:4) {
    lim <- range(c(T_lok[, k], E_lok[, k])); br <- seq(lim[1], lim[2], length = 101)
    par(mar = c(1.8, 1.6, 0.3, 0.4), mgp = c(1, 0.25, 0), tcl = -0.2)
    plot(NA, xlim = lim, ylim = c(0, 1), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
    rect(br[-101], 0, br[-1], 1, col = pal, border = pal); box(); axis(1, at = pretty(lim, 3), cex.axis = 0.9)
  }
}

gambar2 <- function() {
  layout(1)
  par(oma = c(0, 0, 0, 0), mar = c(3, 3.3, 0.6, 0.6), mgp = c(1.9, 0.4, 0), tcl = -0.25, las = 1, family = "serif")
  plot(tb$h, tb$AICc, type = "b", pch = 21, bg = "white", col = "#A50F15", log = "x", xaxt = "n",
       xlab = expression("Bandwidth " * italic(h) * " (log scale)"), ylab = "AICc")
  axis(1, at = tb$h, labels = tb$h, cex.axis = 0.8)
  abline(h = min(tb$AICc) + 2, lty = 2, col = "gray40")
  points(h_opt, min(tb$AICc), pch = 19, cex = 1.2, col = "#A50F15")
  text(h_opt, min(tb$AICc) + 4.8, expression(italic(h) == 8))
}

# Simpan PDF untuk naskah
pdf("fig_local_surfaces.pdf", width = 6.7, height = 4.0, pointsize = 11); gambar1(); dev.off()
pdf("fig_aicc_bandwidth.pdf", width = 4.5, height = 3.0, pointsize = 10); gambar2(); dev.off()

# Tampilkan di panel Plots
gambar1()
gambar2()

judul("SESSION INFO")
print(sessionInfo())
