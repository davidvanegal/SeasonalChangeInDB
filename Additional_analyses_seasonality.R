# =============================================================================
# Additional_analyses_seasonality.R

# Sections
#   1. Whole-community models, pooled metrics, NMDS/PERMANOVA as in betaDiversity.R
#   2. Season x guild and season x body-size interactions (ratio-of-ratios contrasts, Holm)
#   3. Individual-based rarefaction; richness ~ log(N) (more-individuals hypothesis)
#   4. Site-level evenness and dominance
#   5. PERMANOVA with permutations restricted within sites; within-site turnover
#   6. Sensitivity analysis without the three dominant species
#   7. Indicator species: correlation (r.g of multipatt, equal group sizes) with
#      unrestricted and within-site permutations
# =============================================================================
suppressMessages({library(readxl); library(vegan); library(glmmTMB); library(emmeans); library(permute)})
lv <- c("Dry", "Rainy")
d <- as.data.frame(read_excel("DataIAvH.xlsx"))
d$season <- factor(d$season, levels = lv)
sites <- sort(unique(d$site))
cat("Sites:", length(sites), " rows:", nrow(d), " individuals:", sum(d$total), "\n")
print(tapply(d$total, d$season, sum))

tidy <- function(m, term = "seasonRainy") {
  cf <- summary(m)$coefficients$cond[term, ]
  c(est = cf[[1]], se = cf[[2]], z = cf[[3]], p = cf[[4]], ratio = exp(cf[[1]]),
    lo = exp(cf[[1]] - 1.96 * cf[[2]]), hi = exp(cf[[1]] + 1.96 * cf[[2]]))
}
mk <- function(dat, by = NULL) {          # site x season (x group) abundance and richness, zeros included
  g <- if (is.null(by)) list(site = dat$site, season = dat$season) else list(site = dat$site, season = dat$season, grp = dat[[by]])
  a <- aggregate(dat$total, g, sum);                      names(a)[ncol(a)] <- "abund"
  r <- aggregate(dat$species, g, function(x) length(unique(x))); names(r)[ncol(r)] <- "rich"
  x <- merge(a, r)
  full <- if (is.null(by)) expand.grid(site = sites, season = factor(lv, lv), stringsAsFactors = FALSE)
          else expand.grid(site = sites, season = factor(lv, lv), grp = sort(unique(d[[by]])), stringsAsFactors = FALSE)
  x <- merge(full, x, all.x = TRUE); x$abund[is.na(x$abund)] <- 0; x$rich[is.na(x$rich)] <- 0
  x$season <- factor(x$season, lv); x
}

# site x season x species matrix (78 rows)
agg <- aggregate(total ~ site + season + species, d, sum)
mat <- xtabs(total ~ interaction(site, season, sep = "|") + species, agg)
mat <- as.matrix(mat); rn <- rownames(mat)
meta <- data.frame(site = sub("\\|.*", "", rn), season = factor(sub(".*\\|", "", rn), lv), row.names = rn)
cat("Community matrix:", nrow(mat), "site-season rows x", ncol(mat), "species\n")

# ---------------- 1. whole community ----------------
cat("\n\n############ 1. Whole-community models ############\n")
S <- mk(d)
mA <- glmmTMB(abund ~ season + (1 | site), S, family = nbinom2)
mR <- glmmTMB(rich  ~ season + (1 | site), S, family = poisson)
cat("Abundance (NB):\n"); print(round(tidy(mA), 4)); print(as.data.frame(emmeans(mA, ~ season, type = "response"))[, 1:3])
cat("Richness (Poisson):\n"); print(round(tidy(mR), 4)); print(as.data.frame(emmeans(mR, ~ season, type = "response"))[, 1:3])
cat("\nRaw site means:\n"); print(aggregate(cbind(abund, rich) ~ season, S, mean))
cat("Raw site medians:\n"); print(aggregate(cbind(abund, rich) ~ season, S, median))

pool <- xtabs(total ~ season + species, agg)
cat("\nPooled richness:", rowSums(pool > 0), " N:", rowSums(pool), " total species:", ncol(pool), "\n")
H <- diversity(pool, "shannon"); J <- H / log(specnumber(pool))
cat("Shannon H:", round(H, 3), " Pielou J:", round(J, 3), "\n")
hill <- function(x) c(q0 = sum(x > 0), q1 = exp(diversity(x, "shannon")), q2 = diversity(x, "invsimpson"))
print(round(t(apply(pool, 1, hill)), 2))
cat("Shared species:", sum(colSums(pool > 0) == 2), " Jaccard dissimilarity (pools):",
    round(1 - sum(colSums(pool > 0) == 2) / ncol(pool), 3), "\n")
cat("Species only in one season:\n"); print(colnames(pool)[colSums(pool > 0) == 1]); print(pool[, colSums(pool > 0) == 1, drop = FALSE])
top <- sort(colSums(pool), decreasing = TRUE)[1:3]; print(top)
loss <- pool["Dry", names(top)] - pool["Rainy", names(top)]
cat("Net difference (dry - rainy):", sum(pool["Dry", ]) - sum(pool["Rainy", ]), " top-3 contribution:", sum(loss),
    " share:", round(sum(loss) / (sum(pool["Dry", ]) - sum(pool["Rainy", ])), 3), "\n")

hel <- decostand(mat, "hellinger"); dis <- vegdist(hel, "bray")
set.seed(123); print(adonis2(dis ~ season, data = meta, permutations = 9999))
bd <- betadisper(dis, meta$season); print(anova(bd)); print(tapply(bd$distances, meta$season, function(x) c(mean = mean(x), sd = sd(x))))

# ---------------- 2. guild and body-size ----------------
set.seed(2024)
cat("\n\n############ 2. Guild and body-size models ############\n")
cat("Mapping check (species per guild code):\n"); u <- unique(d[, c("FeedingStrategy", "FunctGroup")]); print(u[order(u$FeedingStrategy), ])
for (by in c("FeedingStrategy", "BodySize")) {
  cat("\n\n================ ", by, " ================\n")
  x <- mk(d, by); x$grp <- factor(x$grp)
  cat("Totals by group x season:\n"); print(xtabs(abund ~ grp + season, x))
  m_int <- glmmTMB(abund ~ season * grp + (1 | site), x, family = nbinom2)
  m_add <- glmmTMB(abund ~ season + grp + (1 | site), x, family = nbinom2)
  cat("\nLRT season x group interaction (abundance, NB, site RE):\n"); print(anova(m_add, m_int))
  print(summary(emmeans(m_int, ~ season | grp, type = "response")))
  ct <- contrast(emmeans(m_int, ~ season | grp), "revpairwise")
  cat("\nRainy/dry ratio per group (unadjusted):\n"); print(summary(ct, type = "response", infer = TRUE, adjust = "none"))
  cat("\nRainy/dry ratio per group (Holm):\n"); print(summary(ct, type = "response", adjust = "holm"))
  cc <- contrast(ct, "pairwise", by = NULL)
  cat("\nDifference in log-ratio between groups (ratio of ratios; Holm):\n"); print(summary(cc, infer = TRUE, adjust = "holm"))
  r_add <- glmmTMB(rich ~ season + grp + (1 | site), x, family = poisson)
  r_int <- glmmTMB(rich ~ season * grp + (1 | site), x, family = poisson)
  cat("\nRichness additive model, season term:\n"); print(round(tidy(r_add), 4))
  cat("Richness LRT season x group:\n"); print(anova(r_add, r_int))
  print(summary(contrast(emmeans(r_int, ~ season | grp), "revpairwise"), type = "response", infer = TRUE, adjust = "none"))
}

# ---------------- 3. rarefaction ----------------
cat("\n\n############ 3. Rarefaction and richness ~ log(N) ############\n")
res <- NULL
for (s in sites) {
  xd <- mat[paste0(s, "|Dry"), ]; xr <- mat[paste0(s, "|Rainy"), ]; n <- min(sum(xd), sum(xr))
  res <- rbind(res, data.frame(site = s, n_common = n, Nd = sum(xd), Nr = sum(xr), Sd = sum(xd > 0), Sr = sum(xr > 0),
                               rar_d = rarefy(xd, n), rar_r = rarefy(xr, n)))
}
res$diff <- res$rar_r - res$rar_d
cat("== Paired rarefaction at the smaller N of each site (", nrow(res), "sites ) ==\n")
print(summary(res[, c("n_common", "Nd", "Nr", "rar_d", "rar_r", "diff")]))
cat("Sites with n_common < 10:", sum(res$n_common < 10), "\n")
cat("Mean rarefied richness: dry", round(mean(res$rar_d), 2), " rainy", round(mean(res$rar_r), 2), " mean diff", round(mean(res$diff), 2), "\n")
print(t.test(res$rar_r, res$rar_d, paired = TRUE)); print(wilcox.test(res$rar_r, res$rar_d, paired = TRUE, exact = FALSE))
cat("Sites where rarefied richness higher in rainy / equal / lower:", sum(res$diff > 0), sum(res$diff == 0), sum(res$diff < 0), "\n")
res2 <- subset(res, n_common >= 20); cat("Restricted to sites with n_common >= 20 (n =", nrow(res2), "): mean diff", round(mean(res2$diff), 2), " paired-t p =", signif(t.test(res2$rar_r, res2$rar_d, paired = TRUE)$p.value, 3), "\n")
write.csv(res, "rarefaction_paired.csv", row.names = FALSE)

pool <- rbind(Dry = colSums(mat[meta$season == "Dry", ]), Rainy = colSums(mat[meta$season == "Rainy", ]))
nmin <- min(rowSums(pool))
cat("\nPooled rarefaction at n =", nmin, "(rainy total):\n"); print(rarefy(pool, nmin, se = TRUE))
for (n in c(500, 1000, 2000, 5000, nmin)) cat("n=", n, " dry:", round(rarefy(pool["Dry", ], n), 1), " rainy:", round(rarefy(pool["Rainy", ], n), 1), "\n")
cov <- function(x) { n <- sum(x); f1 <- sum(x == 1); f2 <- sum(x == 2); 1 - f1 / n * ((n - 1) * f1 / ((n - 1) * f1 + 2 * f2)) }
cat("Pooled sample coverage: dry", round(cov(pool["Dry", ]), 4), " rainy", round(cov(pool["Rainy", ]), 4), "\n")
cat("Singletons/doubletons: dry", sum(pool["Dry", ] == 1), sum(pool["Dry", ] == 2), "; rainy", sum(pool["Rainy", ] == 1), sum(pool["Rainy", ] == 2), "\n")
print(round(estimateR(pool), 2))
cur <- NULL
for (s in rownames(pool)) { x <- pool[s, ]; n <- sum(x); grid <- unique(round(c(seq(10, 200, 10), seq(250, 2000, 50), seq(2200, n, length.out = 40), n)))
  r <- rarefy(x, grid, se = TRUE); cur <- rbind(cur, data.frame(season = s, n = grid, S = r[1, ], se = r[2, ])) }
write.csv(cur, "rarefaction_pooled.csv", row.names = FALSE)

S2 <- subset(S, abund > 0); S2$logN <- log(S2$abund)
m_n  <- glmmTMB(rich ~ season + logN + (1 | site), S2, family = poisson)
m_n1 <- glmmTMB(rich ~ season * logN + (1 | site), S2, family = poisson)
cat("\nRichness ~ season + log(N):\n"); print(round(rbind(season = tidy(m_n, "seasonRainy"), logN = tidy(m_n, "logN")), 4))
cat("Season x log(N) LRT:\n"); print(anova(m_n, m_n1))
cat("Spearman correlation of log(N) and richness across site-seasons:", round(cor(S2$logN, S2$rich, method = "spearman"), 3), "\n")

# ---------------- 4. evenness and dominance ----------------
cat("\n\n############ 4. Evenness and dominance per site-season ############\n")
sm <- t(apply(mat, 1, function(x) c(N = sum(x), S = sum(x > 0), H = diversity(x), J = diversity(x) / log(sum(x > 0)),
                                    D1 = exp(diversity(x)), D2 = diversity(x, "invsimpson"), BP = max(x) / sum(x))))
sm <- cbind(meta, sm); sm$J[!is.finite(sm$J)] <- NA
sm <- sm[sm$S >= 2, ]
both <- names(which(table(sm$site) == 2)); sm <- sm[sm$site %in% both, ]
cat("Sites with S >= 2 in both seasons: n =", length(both), "\n")
print(aggregate(cbind(J, D1, D2, BP) ~ season, sm, mean))
for (v in c("J", "D1", "D2", "BP")) { m <- glmmTMB(as.formula(paste(v, "~ season + (1|site)")), sm); cat(v, ": "); print(round(tidy(m), 4)) }
wt <- function(v) { w <- reshape(sm[, c("site", "season", v)], idvar = "site", timevar = "season", direction = "wide"); wilcox.test(w[[3]], w[[2]], paired = TRUE, exact = FALSE)$p.value }
cat("Paired Wilcoxon p: J", signif(wt("J"), 3), " D1", signif(wt("D1"), 3), " D2", signif(wt("D2"), 3), " BP", signif(wt("BP"), 3), "\n")

# ---------------- 5. restricted PERMANOVA and within-site turnover ----------------
cat("\n\n############ 5. PERMANOVA, permutations restricted within site ############\n")
metaP <- meta; metaP$site <- factor(metaP$site)
set.seed(11); print(adonis2(dis ~ season, data = metaP, permutations = how(nperm = 9999, blocks = metaP$site)))
set.seed(11); print(adonis2(dis ~ season, data = metaP, permutations = 9999))
bd <- betadisper(dis, metaP$season); set.seed(11); print(permutest(bd, permutations = how(nperm = 9999, blocks = metaP$site)))
dpa <- vegdist(mat > 0, "jaccard"); set.seed(11); cat("\nJaccard (presence-absence), restricted:\n"); print(adonis2(dpa ~ season, data = metaP, permutations = how(nperm = 9999, blocks = metaP$site)))
pj <- sapply(sites, function(s) { a <- mat[paste0(s, "|Dry"), ] > 0; b <- mat[paste0(s, "|Rainy"), ] > 0; 1 - sum(a & b) / sum(a | b) })
pb <- sapply(sites, function(s) { a <- mat[paste0(s, "|Dry"), ]; b <- mat[paste0(s, "|Rainy"), ]; as.numeric(vegdist(rbind(decostand(rbind(a), "hellinger"), decostand(rbind(b), "hellinger")), "bray")) })
cat("Within-site seasonal Jaccard dissimilarity: mean", round(mean(pj), 3), " median", round(median(pj), 3), "\n")
cat("Within-site seasonal Bray (Hellinger): mean", round(mean(pb), 3), "\n")
amd <- as.matrix(vegdist(mat[meta$season == "Dry", ] > 0, "jaccard"));   cat("Among-site Jaccard, dry season (mean of pairs):", round(mean(amd[lower.tri(amd)]), 3), "\n")
amr <- as.matrix(vegdist(mat[meta$season == "Rainy", ] > 0, "jaccard")); cat("Among-site Jaccard, rainy season:", round(mean(amr[lower.tri(amr)]), 3), "\n")
ab <- as.matrix(vegdist(hel[meta$season == "Dry", ], "bray"));   cat("Among-site Bray(Hellinger), dry:", round(mean(ab[lower.tri(ab)]), 3), "\n")
ab <- as.matrix(vegdist(hel[meta$season == "Rainy", ], "bray")); cat("Among-site Bray(Hellinger), rainy:", round(mean(ab[lower.tri(ab)]), 3), "\n")

# ---------------- 6. sensitivity: remove the three dominant species ----------------
cat("\n\n############ 6. Sensitivity: without the three dominant species ############\n")
dom <- c("Onthophagus bidentatus", "Dichotomius agenor", "Onthophagus marginicollis")
dd <- d[!d$species %in% dom, ]
cat("Individuals left:", sum(dd$total), " (", round(100 * sum(dd$total) / sum(d$total), 1), "%)\n"); print(tapply(dd$total, dd$season, sum))
Sx <- mk(dd)
mA <- glmmTMB(abund ~ season + (1 | site), Sx, family = nbinom2); mR <- glmmTMB(rich ~ season + (1 | site), Sx, family = poisson)
cat("Abundance:"); print(round(tidy(mA), 4)); cat("Richness:"); print(round(tidy(mR), 4))
print(as.data.frame(emmeans(mA, ~ season, type = "response"))[, 1:3]); print(as.data.frame(emmeans(mR, ~ season, type = "response"))[, 1:3])
print(aggregate(cbind(abund, rich) ~ season, Sx, mean))
mx <- xtabs(total ~ season + species, dd); print(round(t(apply(mx, 1, function(x) c(q0 = sum(x > 0), q1 = exp(diversity(x)), q2 = diversity(x, "invsimpson"), J = diversity(x) / log(sum(x > 0))))), 3))
matx <- xtabs(total ~ interaction(site, season, sep = "|") + species, aggregate(total ~ site + season + species, dd, sum)); matx <- as.matrix(matx); matx <- matx[rowSums(matx) > 0, ]
mt <- data.frame(site = sub("\\|.*", "", rownames(matx)), season = factor(sub(".*\\|", "", rownames(matx)), lv))
set.seed(5); dx <- vegdist(decostand(matx, "hellinger"), "bray"); print(adonis2(dx ~ season, data = mt, permutations = 9999))
pk <- mt$site %in% names(which(table(mt$site) == 2)); set.seed(5)
print(adonis2(as.dist(as.matrix(dx)[pk, pk]) ~ season, data = mt[pk, ], permutations = how(nperm = 9999, blocks = factor(mt$site[pk]))))
sp <- xtabs(total ~ species + season, d); sp <- sp[order(-rowSums(sp)), ][1:12, ]; print(cbind(sp, ratio_R_D = round(sp[, "Rainy"] / sp[, "Dry"], 2)))

# ---------------- 7. indicator species ----------------
cat("\n\n############ 7. Indicator species (correlation, 9999 permutations) ############\n")
set.seed(99)
g <- as.numeric(meta$season == "Dry"); nsp <- ncol(mat); B <- 9999
obs <- as.numeric(cor(mat, g))
cnt <- rep(0, nsp)
for (b in 1:B) cnt <- cnt + (abs(as.numeric(cor(mat, sample(g)))) >= abs(obs) - 1e-12)
pu <- (cnt + 1) / (B + 1)
pm <- shuffleSet(length(g), nset = B, control = how(blocks = factor(meta$site), nperm = B))
cnt2 <- rep(0, nsp)
for (b in 1:B) cnt2 <- cnt2 + (abs(as.numeric(cor(mat, g[pm[b, ]]))) >= abs(obs) - 1e-12)
pr <- (cnt2 + 1) / (B + 1)
out <- data.frame(species = colnames(mat), r = round(obs, 3), p_unrestricted = round(pu, 4), p_within_site = round(pr, 4))
out <- out[order(out$p_unrestricted), ]
print(head(out, 12), row.names = FALSE)
cat("\nSignificant (p<0.05) unrestricted:", sum(pu < 0.05), " within-site:", sum(pr < 0.05), "\n")
cat("Positive r (dry-associated) among significant, unrestricted:", sum(obs[pu < 0.05] > 0), "/", sum(pu < 0.05), "\n")
cat("Rainy-associated (r<0), within-site p<0.05:", paste(colnames(mat)[pr < 0.05 & obs < 0], collapse = "; "), "\n")
write.csv(out, "indicator_r.csv", row.names = FALSE)
