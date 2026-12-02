# =============================================================================
# 4EK453 Principy ekonometrie – Přednáška 10: Odlehlá a vlivná pozorování
# Jan Zouhar, Katedra ekonometrie FIS VŠE v Praze
#
# Skript reprodukuje všechny výsledky z prezentace. Spouštějte ho z kořene
# složky kurzu (data se čtou z podsložky data/).
# Řádky „# ---- název ----“ označují bloky, které se zobrazují v prezentaci.
#
# Potřebné balíčky: MASS (je součástí R), quantreg
#   install.packages("quantreg")
# =============================================================================

# ---- nastaveni ----
options(scipen = 10)     # raději víc číslic než vědecký zápis
library(MASS)            # robustní regrese: rlm() (Huberův M-odhad)
library(quantreg)        # mediánová regrese (LAD): rq()


# =============================================================================
# Jeden bod navíc: odlehlé pozorování, páka a vliv (simulovaná data)
# =============================================================================

# ---- sim-data ----
# 20 pozorování, populační přímka y = 2 + 0.5 x
set.seed(10)
x <- round(runif(20, 0, 10), 2)
y <- round(2 + 0.5 * x + rnorm(20), 2)
zaklad <- lm(y ~ x)
# tři varianty jednoho bodu navíc:
# A: obvyklé x, odlehlé y; B: neobvyklé x na přímce; C: neobvyklé x mimo přímku
navic <- data.frame(varianta = c("A", "B", "C"),
                    x = c(mean(x), 20, 20),
                    y = c(mean(y) + 6, 2 + 0.5 * 20, 2))

# ---- sim-varianty ----
# pro každou variantu: páka a Cookova vzdálenost přidaného bodu, nový sklon
sim <- t(sapply(1:3, function(j) {
  m <- lm(c(y, navic$y[j]) ~ c(x, navic$x[j]))
  c(paka = hatvalues(m)[21], student = rstudent(m)[21],
    cook = cooks.distance(m)[21], sklon = coef(m)[[2]])
}))
rownames(sim) <- navic$varianta
round(sim, 3)
coef(zaklad)[[2]]   # sklon bez bodu navíc

# ---- sim-maskovani ----
# dvě stejná pozorování C: jedno druhé „schová“
m2C <- lm(c(y, 2, 2) ~ c(x, 20, 20))
round(c(sklon = coef(m2C)[[2]],
        cook_21 = cooks.distance(m2C)[[21]],
        student_21 = rstudent(m2C)[[21]],
        sklon_bez_21 = coef(lm(c(y, 2) ~ c(x, 20)))[[2]]), 3)


# =============================================================================
# Ceny ojetých Škodovek (data z přednášek 2–6)
# =============================================================================

# ---- skoda-data ----
sk <- read.csv("data/skoda.csv", sep = ";", fileEncoding = "CP1250")
sk$palivo <- factor(sk$palivo)
rovnice <- log(cena) ~ I(km/1000) + rok + model +
  kombi + palivo

# ---- skoda-model ----
m <- lm(rovnice, data = sk)
round(coef(summary(m)), 4)

# ---- diagnostika ----
# páka, studentizovaná rezidua, Cookova vzdálenost, změna koeficientu u roku
diag_sk <- data.frame(
  paka    = hatvalues(m),
  student = rstudent(m),
  cook    = cooks.distance(m),
  dfb_rok = dfbeta(m)[, "rok"]
)
# pět nejvlivnějších aut
nejvlivnejsi <- order(diag_sk$cook, decreasing = TRUE)[1:5]
cbind(sk[nejvlivnejsi, ], round(diag_sk[nejvlivnejsi, ], 3))

# ---- prahy ----
n <- nrow(sk); k1 <- length(coef(m))   # k1 = k + 1 parametrů
c(paka = 2 * k1 / n, cook = 4 / n)
colSums(cbind(paka = diag_sk$paka > 2 * k1 / n,
              student3 = abs(diag_sk$student) > 3,
              cook = diag_sk$cook > 4 / n))

# ---- plot-lm ----
# čtyři diagnostické grafy po odhadu
par(mfrow = c(2, 2))
plot(m)
par(mfrow = c(1, 1))
# graf Cookových vzdáleností
plot(m, which = 4)

# ---- paka-skupiny ----
# malé skupiny mají velkou páku: průměrná páka podle paliva
round(tapply(diag_sk$paka, sk$palivo, mean), 3)
table(sk$palivo)

# ---- felicia ----
# nejvlivnější auto: Felicia z roku 1988
# (Felicia se vyráběla 1994–2001)
sk[259, ]
table(sk$model, sk$rok)["Felicia", ]

# ---- oprava ----
# oprava zřejmého překlepu (1988 -> 1998) a srovnání s vyřazením auta
sk_opr <- sk
sk_opr$rok[259] <- 1998
m_opr <- lm(rovnice, data = sk_opr)
m_bez <- lm(rovnice, data = sk[-259, ])
round(cbind(puvodni = coef(m), oprava = coef(m_opr),
            bez_259 = coef(m_bez)), 4)

# ---- octavia ----
# druhé podezřelé auto: Octavia kombi 2000 za 880 tisíc
d_opr <- cooks.distance(m_opr)
round(sort(d_opr, decreasing = TRUE)[1:3], 3)
subset(sk_opr, model == "Octavia" & rok == 2000 & kombi == 1)

# ---- loo ----
# vynechání pozorování bez nového odhadu:
# b - b(-i) = (X'X)^(-1) x_i' u_i / (1 - h_ii)
X <- model.matrix(m)
i <- 259
# loo = leave one out (reziduum z regrese bez i)
u_loo <- resid(m)[i] / (1 - hatvalues(m)[i])
zmena <- solve(crossprod(X), X[i, ]) * u_loo
round(cbind(vzorec = zmena,
            dfbeta = dfbeta(m)[i, ],
            znovu = coef(m) - coef(m_bez)), 5)

# ---- skoda-robust ----
# robustní regrese na původních datech (s překlepem): koeficient u roku
round(c(ols = coef(m)[["rok"]],
        huber = coef(rlm(rovnice, data = sk))[["rok"]],
        lad = coef(rq(rovnice, data = sk))[["rok"]],
        ols_oprava = coef(m_opr)[["rok"]]), 4)


# =============================================================================
# Volební účast v obcích 2010: velká data
# =============================================================================

# ---- obce-data ----
obce <- read.csv("data/obce_v_CR.csv", fileEncoding = "CP1250")
obce <- subset(obce, rok == 2010)
rovnice_obce <- ucast ~ referendum + log_velikost +
  nezamestnanost + vek_75plus

# ---- obce-model ----
mo <- lm(rovnice_obce, data = obce)
r_o <- rstudent(mo)
c(n = nrow(obce), student_nad_2 = sum(abs(r_o) > 2),
  podil_nad_2 = mean(abs(r_o) > 2), student_nad_3 = sum(abs(r_o) > 3),
  max_cook = max(cooks.distance(mo)))

# ---- obce-odlehle ----
# obce s největšími studentizovanými rezidui
nej <- order(abs(r_o), decreasing = TRUE)[1:5]
cbind(obce[nej, c("obec", "ucast")],
      student = round(r_o[nej], 2),
      cook = round(cooks.distance(mo)[nej], 4))

# ---- obce-rozptyl ----
# rozptýlenost reziduí podle velikosti obce (pětiny)
petina <- cut(obce$log_velikost, quantile(obce$log_velikost, 0:5 / 5),
              include.lowest = TRUE, labels = 1:5)
round(rbind(median_obyvatel = tapply(exp(obce$log_velikost), petina, median),
            sd_rezidui = tapply(resid(mo), petina, sd)), 1)

# ---- obce-praha ----
# páka Prahy: velikost v logaritmu vs. v počtu obyvatel
obce$velikost <- exp(obce$log_velikost)
m_lin <- lm(ucast ~ referendum + velikost + nezamestnanost + vek_75plus,
            data = obce)
praha <- which.max(obce$velikost)
round(c(log = hatvalues(mo)[[praha]], pocet = hatvalues(m_lin)[[praha]]), 4)


# =============================================================================
# Robustní regrese
# =============================================================================

# ---- robust ----
# Huberův M-odhad (výchozí k = 1.345)
m_huber <- rlm(rovnice_obce, data = obce)
# mediánová regrese (LAD, tau = 0.5)
m_lad <- rq(rovnice_obce, data = obce)
round(cbind(ols = coef(mo), huber = coef(m_huber),
            lad = coef(m_lad)), 3)

# ---- huber-vahy ----
# váhy < 1: pozorování s velkými rezidui
summary(m_huber$w)
sum(m_huber$w < 1)

# ---- robust-se ----
# směrodatné chyby efektu referenda
round(c(ols = coef(summary(mo))["referendum", 2],
        huber = coef(summary(m_huber))["referendum", 2],
        lad = summary(m_lad, se = "nid")$coefficients["referendum", 2]), 3)

# ---- kvantily ----
# efekt referenda v různých kvantilech
kv <- rq(rovnice_obce, data = obce,
         tau = c(0.1, 0.25, 0.5, 0.75, 0.9))
round(coef(kv)["referendum", ], 2)

# ---- rozdil-ols-lad ----
# průměr minus medián reziduí (bez / s referendem)
tapply(resid(mo), obce$referendum,
       function(u) round(mean(u) - median(u), 2))
# velikost obce pružněji (přirozený spline)
rovnice_spl <- ucast ~ referendum +
  splines::ns(log_velikost, 6) +
  nezamestnanost + vek_75plus
m_spl <- lm(rovnice_spl, data = obce)
lad_spl <- rq(rovnice_spl, data = obce)
round(c(ols = coef(m_spl)[["referendum"]],
        lad = coef(lad_spl)[["referendum"]]), 2)

# ---- rozdil-bootstrap ----
# směrodatná chyba rozdílu OLS - LAD (bootstrap, 200 výběrů)
set.seed(453)
rozdil <- replicate(200, {
  s <- obce[sample(nrow(obce), replace = TRUE), ]
  coef(lm(rovnice_obce, data = s))[["referendum"]] -
    coef(rq(rovnice_obce, data = s, method = "fn"))[["referendum"]]
})
round(c(rozdil = coef(mo)[["referendum"]] - coef(m_lad)[["referendum"]],
        se = sd(rozdil)), 2)
