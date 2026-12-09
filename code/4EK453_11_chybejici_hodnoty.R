# =============================================================================
# 4EK453 Principy ekonometrie – Přednáška 11: Chybějící hodnoty
# Jan Zouhar, Katedra ekonometrie FIS VŠE v Praze
#
# Skript reprodukuje všechny výsledky z prezentace. Spouštějte ho z kořene
# složky kurzu (data se čtou z podsložky data/).
# Řádky „# ---- název ----“ označují bloky, které se zobrazují v prezentaci.
#
# Potřebné balíčky: mice (vícenásobná imputace), lavaan (FIML)
#   install.packages(c("mice", "lavaan"))
# Simulace v části „Kdy vadí vyřazení neúplných řádků“ běží zhruba 10 minut
# (pro rychlé vyzkoušení stačí snížit počet výběrů R_sim).
# =============================================================================

# ---- nastaveni ----
options(scipen = 10)     # raději víc číslic než vědecký zápis
library(mice)            # vícenásobná imputace: mice(), with(), pool()
library(lavaan)          # metoda maximální věrohodnosti s chybějícími hodnotami (FIML)


# =============================================================================
# Card (1995): výnos ze vzdělání, IQ jako kontrolní proměnná za nadání
# =============================================================================

# ---- card-data ----
card <- read.csv("data/card.csv")
rovnice <- lwage ~ educ + exper + I(exper^2) +
  black + south + smsa + IQ

# ---- card-chybi ----
# kolik hodnot chybí a kolik řádků je úplných
colSums(is.na(card))[c("IQ", "KWW")]
mean(complete.cases(card[, all.vars(rovnice)]))
# liší se muži bez známého IQ v tom, co pozorujeme?
chybi_IQ <- is.na(card$IQ)
promenne <- c("lwage", "educ", "exper",
              "black", "south")
round(
  sapply(
    card[, promenne],
    function(v) tapply(v, chybi_IQ, mean)),
  3)

# ---- card-modely ----
# (1) analýza úplných pozorování: lm() řádky s NA sám vynechá
m_uplne <- lm(rovnice, data = card)
# (2) chybějící IQ nahradíme průměrem
card_pr <- card
card_pr$IQ[chybi_IQ] <- mean(card$IQ, na.rm = TRUE)
m_prumer <- lm(rovnice, data = card_pr)
# (3) průměr + indikátor chybění (dummy proměnná)
card_pr$IQ_chybi <- as.numeric(chybi_IQ)
m_indikator <- lm(update(rovnice, ~ . + IQ_chybi), data = card_pr)
sapply(list(uplne = m_uplne, prumer = m_prumer, indikator = m_indikator),
       function(m) c(n = nobs(m), educ = coef(m)[["educ"]]))

# ---- card-vzorek ----
# model bez IQ: na všech mužích, pak jen na mužích se známým IQ
m_bez_IQ <- lm(update(rovnice, ~ . - IQ), data = card)
m_bez_IQ_stejne <- update(m_bez_IQ,
                          data = card[!chybi_IQ, ])
# model s IQ (lm() sám vyřadí muže bez známého IQ)
m_s_IQ <- lm(rovnice, data = card)
sapply(list(bez_IQ = m_bez_IQ,
            bez_IQ_stejne = m_bez_IQ_stejne,
            s_IQ = m_s_IQ),
       function(m) c(n = nobs(m),
                     educ = coef(m)[["educ"]]))

# ---- card-regresni ----
# (4) chybějící IQ nahradíme predikcí z regrese
# (jedno „nejlepší“ číslo pro každého muže)
pom <- lm(IQ ~ lwage + educ + exper + black +
            south + smsa + KWW, data = card)
# doplnit jde jen muže, u kterých známe KWW
dopln <- chybi_IQ & !is.na(card$KWW)
card_reg <- card
card_reg$IQ[dopln] <- predict(pom, card[dopln, ])
m_regresni <- lm(rovnice, data = card_reg)

# ---- card-regresni-vysledek ----
coef(summary(m_regresni))[c("educ", "IQ"), 1:2]


# =============================================================================
# Vícenásobná imputace na datech Card
# =============================================================================

# ---- card-mi-rucne ----
# imputační model pro IQ z mužů se známým IQ
imp_mod <- lm(IQ ~ lwage + educ + exper + black + south +
                smsa + south66 + smsa66 + nearc4, data = card)
Z <- model.matrix(delete.response(terms(imp_mod)),
                  card[chybi_IQ, ])
s2 <- sigma(imp_mod)^2; df <- df.residual(imp_mod)
set.seed(11); m <- 20; b <- se <- numeric(m)
for (j in 1:m) {
  # 1. nejistota v parametrech
  s2_j <- s2 * df / rchisq(1, df)
  g_j <- MASS::mvrnorm(1, coef(imp_mod),
                       vcov(imp_mod) / s2 * s2_j)
  # 2. predikce + náhodná složka
  d_j <- card; d_j$IQ[chybi_IQ] <- Z %*% g_j +
    rnorm(sum(chybi_IQ), sd = sqrt(s2_j))
  m_j <- lm(rovnice, data = d_j)  # 3. analytický model
  b[j] <- coef(m_j)[["educ"]]
  se[j] <- sqrt(vcov(m_j)["educ", "educ"])
}
# 4. Rubinova pravidla
c(b = mean(b), se = sqrt(mean(se^2) + (1 + 1/m) * var(b)))

# ---- card-mi ----
# imputační model: proměnné modelu (i lwage!)
# a pomocné proměnné, které v modelu nejsou
card_imp <- card[, c("lwage", "educ", "exper", "black",
                     "south", "smsa", "IQ", "KWW",
                     "south66", "smsa66", "nearc4")]
imp <- mice(card_imp, m = 20, seed = 11,
            printFlag = FALSE)
fit <- with(imp, lm(lwage ~ educ + exper + I(exper^2) +
                      black + south + smsa + IQ))
vysledek <- pool(fit)
summary(vysledek)[c(2, 8), c("term", "estimate",
                             "std.error")]

# ---- card-konvergence ----
# konvergence: 5 řetězců po 20 cyklech; průměr
# a směrodatná odchylka doplněných hodnot po cyklech
imp_k <- mice(card_imp, m = 5, maxit = 20, seed = 2,
              printFlag = FALSE)
plot(imp_k, c("IQ", "KWW"))

# ---- card-rubin ----
# Rubinova pravidla ručně pro koeficient u IQ
odhady <- sapply(fit$analyses,
                 function(m) coef(m)[["IQ"]])
rozptyly <- sapply(fit$analyses,
                   function(m) vcov(m)["IQ", "IQ"])
M <- length(odhady)
W <- mean(rozptyly)        # rozptyl uvnitř imputací
B <- var(odhady)           # rozptyl mezi imputacemi
T <- W + (1 + 1 / M) * B   # celkový rozptyl
c(odhad = mean(odhady), se = sqrt(T),
  se_jen_W = sqrt(W), podil_B = (1 + 1 / M) * B / T)

# ---- card-fiml ----
# FIML: věrohodnost z toho, co u každého muže
# pozorujeme (balíček lavaan); exper^2 a IQ
# přeškálované, aby měly rozptyly podobného řádu
card$exper2 <- card$exper^2 / 100
card$IQ10 <- card$IQ / 10
rovnice_fiml <- "lwage ~ educ + exper + exper2 +
                 black + south + smsa + IQ10"
m_fiml <- sem(rovnice_fiml, data = card,
              missing = "ml", fixed.x = FALSE)
parameterEstimates(m_fiml)[c(1, 7),
                           c("rhs", "est", "se")]

# ---- card-delta ----
# citlivostní analýza (MNAR): co kdyby muži bez známého IQ měli IQ o delta bodů nižší,
# než předpovídá imputační model?
citlivost <- sapply(c(0, -5, -10, -15), function(delta) {
  post <- make.post(card_imp)
  post["IQ"] <- paste("imp[[j]][, i] <- imp[[j]][, i] +", delta)
  imp_d <- mice(card_imp, m = 20, post = post, seed = 11, printFlag = FALSE)
  s <- summary(pool(with(imp_d, lm(lwage ~ educ + exper + I(exper^2) +
                                     black + south + smsa + IQ))))
  c(delta = delta, educ = s$estimate[2], se_educ = s$std.error[2],
    IQ = s$estimate[8])
})
round(t(citlivost), 4)

# ---- sim-uvod ----


# =============================================================================
# Simulace: kdy vadí vyřazení neúplných řádků a kdy jednoduché náhražky
# x1 ~ N(0, 1), x2 = 0.6 x1 + e, e ~ N(0, 0.8^2)  (var(x2) = 1, corr = 0.6)
# y = 1 + x1 + x2 + u, u ~ N(0, 1); sledujeme efekt x1 (= 1)
# kontrolní proměnná x2 chybí u 40 % pozorování
# =============================================================================

# ---- sim-funkce ----
jeden_vyber <- function(mechanismus, n = 500) {
  x1 <- rnorm(n)
  x2 <- 0.6 * x1 + rnorm(n, sd = 0.8)
  y  <- 1 + x1 + x2 + rnorm(n)
  # na čem závisí, zda x2 chybí (chybí u 40 % s nejvyšší hodnotou s)
  s <- switch(mechanismus, nic = rnorm(n), x1 = x1, y = y, x2 = x2)
  chybi <- rank(s + rnorm(n, sd = 0.3)) > 0.6 * n
  d <- data.frame(y, x1, x2)
  d$x2[chybi] <- NA
  # odhad efektu x1 a zda 95% interval spolehlivosti pokryl skutečnou 1
  vysl <- function(b, se) c(b = b, pokryti = abs(b - 1) < 1.96 * se)
  z_lm <- function(m) vysl(coef(m)[["x1"]], sqrt(vcov(m)["x1", "x1"]))
  dp <- d; dp$x2[chybi] <- mean(d$x2, na.rm = TRUE); dp$m2 <- as.numeric(chybi)
  dr <- d; dr$x2[chybi] <- predict(lm(x2 ~ x1 + y, d), d[chybi, ])
  mi <- function(data, bez_y = FALSE) {
    pred <- make.predictorMatrix(data)
    if (bez_y) pred[, "y"] <- 0          # chyba: imputace bez y
    imp <- mice(data, m = 5, method = "norm", predictorMatrix = pred,
                printFlag = FALSE)
    s <- summary(pool(with(imp, lm(y ~ x1 + x2))))
    vysl(s$estimate[2], s$std.error[2])
  }
  rbind(uplne     = z_lm(lm(y ~ x1 + x2, d)),
        prumer    = z_lm(lm(y ~ x1 + x2, dp)),
        indikator = z_lm(lm(y ~ x1 + x2 + m2, dp)),
        regresni  = z_lm(lm(y ~ x1 + x2, dr)),
        mi        = mi(d),
        mi_bez_y  = mi(d, bez_y = TRUE))
}

# ---- sim-beh ----
R_sim <- 1000   # počet výběrů (běží asi 10 minut)
set.seed(11)
mech <- c(nic = "nic", x1 = "x1", y = "y", x2 = "x2")
simulace <- lapply(mech, function(mech)
  apply(replicate(R_sim, jeden_vyber(mech)), c(1, 2), mean))
# průměrný odhad efektu x1 (skutečnost = 1) a pokrytí 95% intervalů
round(sapply(simulace, function(s) s[, "b"]), 2)
round(sapply(simulace, function(s) s[, "pokryti"]), 2)

# ---- sim-q ----
# výběr podle nepozorované proměnné q: y = 1 + x1 + q + u,
# q nezávisí na x1 a v modelu není; řádek chybí u 40 %
# s nejvyšší hodnotou s
vyber_q <- function(podle, n = 500) {
  x1 <- rnorm(n); q <- rnorm(n)
  y <- 1 + x1 + q + rnorm(n)
  s <- switch(podle, q = q, x1_q = x1 + q, y = y)
  chybi <- rank(s + rnorm(n, sd = 0.3)) > 0.6 * n
  m <- lm(y ~ x1, subset = !chybi)
  b <- coef(m)[["x1"]]; se <- sqrt(vcov(m)["x1", "x1"])
  c(b = b, pokryti = abs(b - 1) < 1.96 * se)
}
set.seed(11)
sim_q <- sapply(c(q = "q", x1_q = "x1_q", y = "y"),
                function(p) rowMeans(replicate(2000, vyber_q(p))))
round(sim_q, 2)


# =============================================================================
# UN98: plodnost a vzdělání žen ve 207 zemích
# =============================================================================

# ---- un-data ----
un <- read.csv("data/un98.csv", stringsAsFactors = TRUE)
un$log_hdp <- log(un$hdp)
un$hdp <- NULL
colSums(is.na(un[, -1]))
# ---- un-vzory ----
# vzory chybějících hodnot (1 = pozorováno, 0 = chybí)
vybrane <- c("plodnost", "vzdelani_zen", "log_hdp",
             "antikoncepce", "umrtnost")
md.pattern(un[, vybrane], plot = FALSE)

# ---- un-uplne ----
rovnice_un <- plodnost ~ vzdelani_zen + log_hdp + region
m_un <- lm(rovnice_un, data = un)
nobs(m_un)
coef(summary(m_un))[2:3, 1:2]
# v jakých zemích vzdělání žen chybí?
tapply(un$log_hdp, is.na(un$vzdelani_zen), mean, na.rm = TRUE)

# ---- un-mi ----
# pomocné proměnné (antikoncepce, úmrtnost, ...) do
# modelu pro plodnost nepatří, ale pomáhají odhadnout
# chybějící vzdělání; un[, -1] = vše kromě názvu země
imp_un <- mice(un[, -1], m = 30, seed = 11,
               printFlag = FALSE)
fit_un <- with(imp_un, lm(plodnost ~ vzdelani_zen +
                            log_hdp + region))
summary(pool(fit_un))[2:3, c("term", "estimate",
                             "std.error")]
# podíl chybějící informace
pool(fit_un)$pooled[2:3, c("term", "fmi")]

# ---- un-mi-bez-pomocnych ----
imp_un0 <- mice(un[, c("plodnost", "vzdelani_zen", "log_hdp", "region")],
                m = 30, seed = 11, printFlag = FALSE)
summary(pool(with(imp_un0, lm(plodnost ~ vzdelani_zen + log_hdp + region))))[
  2:3, c("term", "estimate", "std.error")]
# negramotnost žen jako pomocná proměnná: jak silně souvisí se vzděláním?
cor(un$vzdelani_zen, un$negramotnost_zen, use = "pairwise.complete.obs")
