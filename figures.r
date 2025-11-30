library(tidyverse)
library(ape)
library(phangorn)

build_results <- function(dir = ".") {
  files <- list.files(dir, full.names = TRUE)
  
  true_files <- files[
    grepl("\\.tre$", files) &
      !grepl("tnttre\\.tre$", files) &
      !grepl("\\.nex\\.treefile$", files)
  ]
  
  mp_files   <- files[grepl("mpts\\.tnttre\\.tre$", files)]
  ml_files   <- files[grepl("\\.nex\\.treefile$",   files)]
  
  get_rep_id <- function(path) {
    f <- basename(path)
    sub("^(.*rep_[0-9]+).*", "\\1", f)
  }
  
  rep_true <- setNames(true_files,
                       vapply(true_files, get_rep_id, "", USE.NAMES = FALSE))
  rep_mp   <- setNames(mp_files,
                       vapply(mp_files,   get_rep_id, "", USE.NAMES = FALSE))
  rep_ml   <- setNames(ml_files,
                       vapply(ml_files,   get_rep_id, "", USE.NAMES = FALSE))
  
  common_ids <- Reduce(intersect, list(names(rep_true), names(rep_mp), names(rep_ml)))
  
  parse_params <- function(id) {
    kappa  <- sub(".*kappa_([^_]+)_.*",   "\\1", id)
    sigma  <- sub(".*sigma_([^_]+)_.*",   "\\1", id)
    lambda <- sub(".*lambda0_([^_]+)_.*", "\\1", id)
    rep    <- sub(".*rep_([0-9]+).*",     "\\1", id)
    
    list(
      kappa  = suppressWarnings(as.numeric(kappa)),
      sigma  = sigma,
      lambda = lambda,
      rep    = as.integer(rep)
    )
  }
  
  aligned_rf_and_ext <- function(tr1, tr2) {
    tr1 <- ape::multi2di(ape::unroot(tr1))
    tr2 <- ape::multi2di(ape::unroot(tr2))
    
    common <- intersect(tr1$tip.label, tr2$tip.label)
    if (length(common) < 4L) {
      return(list(dist = NA_real_, extinct = NA_integer_))
    }
    
    drop1 <- setdiff(tr1$tip.label, common)
    drop2 <- setdiff(tr2$tip.label, common)
    extinct <- length(drop1) + length(drop2)
    
    tr1a <- if (length(drop1)) ape::drop.tip(tr1, drop1) else tr1
    tr2a <- if (length(drop2)) ape::drop.tip(tr2, drop2) else tr2
    
    if (length(tr1a$tip.label) != length(tr2a$tip.label)) {
      return(list(dist = NA_real_, extinct = extinct))
    }
    
    d <- tryCatch(
      as.numeric(phangorn::RF.dist(tr1a, tr2a, rooted = FALSE, normalize = FALSE)),
      error = function(e) NA_real_
    )
    
    list(dist = d, extinct = extinct)
  }
  
  res <- vector("list", length(common_ids))
  
  for (i in seq_along(common_ids)) {
    id <- common_ids[i]
    
    f_true <- rep_true[[id]]
    f_mp   <- rep_mp[[id]]
    f_ml   <- rep_ml[[id]]
    
    tr_true <- ape::read.tree(f_true)
    tr_mp   <- ape::read.tree(f_mp)
    tr_ml   <- ape::read.tree(f_ml)
    
    pars <- parse_params(id)
    
    mp_res <- aligned_rf_and_ext(tr_true, tr_mp)
    ml_res <- aligned_rf_and_ext(tr_true, tr_ml)
    
    res[[i]] <- list(
      id            = id,
      kappa         = pars$kappa,
      sigma         = pars$sigma,
      lambda        = pars$lambda,
      rep           = pars$rep,
      true_tree     = tr_true,
      mp_tree       = tr_mp,
      ml_tree       = tr_ml,
      dist_true_mp  = mp_res$dist,
      dist_true_ml  = ml_res$dist,
      extinct       = mp_res$extinct
    )
  }
  
  df <- data.frame(
    id           = vapply(res, `[[`, "",  "id"),
    kappa        = vapply(res, `[[`, NA_real_, "kappa"),
    sigma        = vapply(res, `[[`, "",  "sigma"),
    lambda       = vapply(res, `[[`, "",  "lambda"),
    rep          = vapply(res, `[[`, NA_integer_, "rep"),
    dist_true_mp = vapply(res, `[[`, NA_real_, "dist_true_mp"),
    dist_true_ml = vapply(res, `[[`, NA_real_, "dist_true_ml"),
    extinct      = vapply(res, `[[`, NA_integer_, "extinct"),
    stringsAsFactors = FALSE
  )
  
  df$true_tree <- lapply(res, `[[`, "true_tree")
  df$mp_tree   <- lapply(res, `[[`, "mp_tree")
  df$ml_tree   <- lapply(res, `[[`, "ml_tree")
  
  df
}

res <- build_results(dir = "./results")

rf_summary <- res %>%
  pivot_longer(
    cols = c(dist_true_mp, dist_true_ml),
    names_to = "method",
    values_to = "dist"
  ) %>%
  mutate(
    method = recode(method,
                    dist_true_mp = "MP",
                    dist_true_ml = "ML"),
    sigma  = factor(sigma),
    lambda = factor(lambda),
    kappa  = factor(
      kappa,
      levels = c(1, 1500),
      labels = c("low", "high")
    )
  ) %>%
  group_by(kappa, sigma, lambda, method) %>%
  summarise(
    n    = n(),
    mean = mean(dist, na.rm = TRUE),
    se   = sd(dist,  na.rm = TRUE) / sqrt(n),
    .groups = "drop"
  ) %>%
  mutate(
    ci_low  = mean - 1.96 * se,
    ci_high = mean + 1.96 * se
  )

lambda_labs <- c(
  "1e-05" = "Slow speciation",
  "0.0001" = "Rapid speciation"
)

sigma_labs <- c(
  "1e-06" = "Slow optimum movement",
  "0.0001" = "Rapid optimum movement"
)

top_dist_plot <- ggplot(rf_summary,
                        aes(x = kappa,
                            y = mean,
                            colour = method,
                            group = method)) +
  geom_line(position = position_dodge(width = 0.6), linewidth = 1.1) +
  geom_point(position = position_dodge(width = 0.6), size = 3) +
  geom_errorbar(
    aes(ymin = ci_low, ymax = ci_high),
    width = 0.25,
    linewidth = 0.9,
    position = position_dodge(width = 0.6)
  ) +
  facet_grid(
    lambda ~ sigma,
    labeller = labeller(
      lambda = lambda_labs,
      sigma  = sigma_labs
    )
  ) +
  labs(
    x = "Genetic Constraint",
    y = "Topological distance between true and inferred tree",
    colour = "Optimality criterion"
  ) +
  theme_bw(base_size = 18) +
  theme(
    strip.text   = element_text(size = 18),
    axis.title   = element_text(size = 20),
    legend.title = element_text(size = 18),
    legend.text  = element_text(size = 18),
    legend.position = "top"
  )

ggsave("./figures/topological_distance.pdf", top_dist_plot,
       width = 10, height = 8, dpi = 500)

ext_data <- res %>%
  mutate(
    sigma  = factor(sigma),
    lambda = factor(lambda),
    kappa  = factor(kappa,
                    levels = c(1, 1500),
                    labels = c("low", "high"))
  ) %>%
  select(kappa, sigma, lambda, extinct)

ext_plot <- ggplot(ext_data,
                   aes(x = kappa, y = extinct)) +
  geom_boxplot(outlier.shape = NA, fill = "grey80") +
  facet_grid(
    lambda ~ sigma,
    labeller = labeller(
      lambda = lambda_labs,
      sigma  = sigma_labs
    )
  ) +
  labs(
    x = "Genetic Constraint",
    y = "Extinction Count"
  ) +
  theme_bw(base_size = 18) +
  theme(
    strip.text   = element_text(size = 18),
    axis.title   = element_text(size = 20),
    legend.position = "none"
  )

ggsave("./figures/extinction.pdf", ext_plot,
       width = 10, height = 8, dpi = 500)
