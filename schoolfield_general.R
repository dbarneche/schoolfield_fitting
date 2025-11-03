#################
# NEEDED PACKAGES
#################
library(tidyverse)
library(patchwork)
library(tidybayes)
library(LaplacesDemon)
library(brms)
library(rlang)
options(mc.cores = parallel::detectCores())
rstan::rstan_options(auto_write = TRUE)

###################
# GENERAL FUNCTIONS
###################
read_file <- function(file_name, ...) {
  read.csv(file_name, header = TRUE, stringsAsFactors = FALSE, ...)
}

rounded <- function(value, precision = 1) {
  sprintf(paste0("%.", precision, "f"), round(value, precision))
}

run_rate_model <- function(data) {
  # priors can be tweaked based on data if needed
  # site (b–d) are set as deviations from the reference value (site a)
  priors <- prior(normal(1, 2), nlpar = "lnbots") +
    prior(normal(1, 1), nlpar = "lnbots", coef = "siteb") +
    prior(normal(1, 1), nlpar = "lnbots", coef = "sitec") +
    prior(normal(1, 1), nlpar = "lnbots", coef = "sited") +
    prior(normal(3, 1), nlpar = "ei", lb = 0) +
    prior(normal(-2, 2), nlpar = "erprime") +
    prior(normal(0.5, 1), nlpar = "toptprime") +
    prior(normal(0, 1), nlpar = "toptprime", coef = "siteb") +
    prior(normal(0, 1), nlpar = "toptprime", coef = "sitec") +
    prior(normal(0, 1), nlpar = "toptprime", coef = "sited") +
    prior(normal(0, 1), class = "sigma", lb = 0)
  # Fit model to log-transformed data. If data contains negative values (e.g.,
  # negative net photosynthesis), rescale to cancel out negative values prior
  # to taking the log.
  # Parameters Er and Topt will be indirectly estimated via two transformed
  # parameters: erprime and toptprime--this makes it easier to constrain the
  # sampler.
  # checkout using function rst from package LaplacesDemon
  # hist((295 + plogis(rst(1000, mu = 0, sigma = 0.5, nu = 20)) * 30) - 273.15,
  #      xlab = "Temperature (oC)")
  eqn <- brms::bf(ln_rates ~ lnbots +
                    er * inv_kt - log(1 + er / (ei - er) *
                      exp(ei / boltzmann_k * (1 / topt - 1 / temp_kelvin))),
                  # constrain 295 < topt < 318 K, i.e. 15–45˚C, though range
                  # range can be adapted depending on data
                  # model will estimate transformed parameter toptprime
                  brms::nlf(topt ~ 295 + inv_logit(toptprime) * 30),
                  # constrain Er < Ei, model will estimate transformed
                  # parameter erprime
                  brms::nlf(er ~ ei / (1 + exp(-erprime))),
                  # Below you set whether the parameters should vary by
                  # covariate(s) or not (just 1). Tweak as necessary, example
                  # below assumes bots and topt vary by site, but er and ei are
                  # invariable. This could be changed.
                  erprime + ei ~ 1,
                  lnbots + toptprime ~ site,
                  nl = TRUE)
  data$boltzmann_k <- 8.62e-5
  set.seed(1)
  brms::brm(
    eqn, data = data, family = gaussian(), prior = priors, init = 0,
    chains = 4, cores = 4, iter = 1e4, seed = 10,
    control = list(adapt_delta = 0.8, max_treedepth = 10),
    save_pars = brms::save_pars(all = TRUE)
  )
}

return_topt <- function(model) {
  # Note that if you have covariates for toptprime as above, estimates from
  # non-reference sites need to be summed to the reference to get the full
  # covariate-level estimate (like any other regular contrast).
  # `names(brms::as_draws_df(model))` for full list of values
  brms::as_draws_df(model, variable = "^b\\_toptprime", regex = TRUE) |>
    dplyr::rename_with(~gsub("^b\\_", "", .x)) |>
    dplyr::rename_with(~gsub("toptprime\\_", "", .x)) |>
    dplyr::rename(sitea = Intercept) |>
    dplyr::mutate(across(!ends_with("a"), ~sitea + .x)) |>
    dplyr::mutate(across(everything(), ~295 + plogis(.x) * 30))
}

return_er <- function(model) {
  # Same as above, make sure values are calculated for each covariate level
  # separately if model is tweaked to expect that
  brms::as_draws_df(model, variable = "^b\\_e", regex = TRUE) |>
    dplyr::rename_with(~gsub("^b\\_", "", .x)) |>
    dplyr::rename_with(~gsub("\\_Intercept", "", .x)) |>
    dplyr::mutate(er = ei / (1 + exp(-erprime)))
}

make_summary_table <- function(model) {
  topts <- return_topt(model) |>
    data.frame() |>
    dplyr::select(starts_with("site"))
  qts_topt <- topts |>
    apply(2, quantile, probs = c(0.025, 0.975)) |>
    t() |>
    cbind(mean = colMeans(topts), sd = apply(topts, 2, sd), ... = _) |>
    data.frame(check.names = FALSE)
  ers <- return_er(model) |>
    data.frame() |>
    dplyr::select(er)
  qts_er <- quantile(ers$er, probs = c(0.025, 0.975)) |>
    t() |>
    cbind(mean = colMeans(ers), sd = apply(ers, 2, sd), ... = _) |>
    data.frame(check.names = FALSE)
  tab <- brms::fixef(model, robust = FALSE) |>
    data.frame(check.names = FALSE) |>
    tibble::rownames_to_column(var = "Parameter") |>
    tidyr::separate(Parameter, into = c("Parameter", "site"), sep = "_") |>
    dplyr::mutate(site = gsub("Intercept", "sitea", site)) |>
    dplyr::arrange(Parameter, site) |>
    dplyr::mutate(Parameter = gsub("prime", "", Parameter),
                  site = gsub("site", "", site))
  tab$Estimate[tab$Parameter == "topt"] <- qts_topt$mean
  tab$Est.Error[tab$Parameter == "topt"] <- qts_topt$sd
  tab$Q2.5[tab$Parameter == "topt"] <- qts_topt$`2.5%`
  tab$Q97.5[tab$Parameter == "topt"] <- qts_topt$`97.5%`
  tab$Estimate[tab$Parameter == "er"] <- qts_er$mean
  tab$Est.Error[tab$Parameter == "er"] <- qts_er$sd
  tab$Q2.5[tab$Parameter == "er"] <- qts_er$`2.5%`
  tab$Q97.5[tab$Parameter == "er"] <- qts_er$`97.5%`
  tab$site[tab$Parameter %in% c("ei", "er")] <- "all"
  tab
}

# This calculates inverse temperature based on Gilooly et al. 2001 Science
# temp_kelvin is the measurement temperature in Kelvin
# mean_temp_k is a mean standardising temperature (can be the mean across entire datase) in Kelvin
calc_inv_kt <- function(temp_kelvin, mean_temp_k) {
  1 / 8.62e-5 * (1 / mean_temp_k - 1 / temp_kelvin)
}

# Simulate site-specific data using Schoolfield-Sharpe equation
# see doi: 10.1111/ele.12309
schoolfield <- function(pars, temp_kelvin, ...) {
  bots <- pars$bots
  er <- pars$er
  ei <- pars$ei
  topt <- pars$topt
  bots * exp(er * calc_inv_kt(temp_kelvin, ...)) /
    (1 + er / (ei - er) * exp(ei / 8.62e-5 * (1 / topt - 1 / temp_kelvin)))
}

###################
# FIGURES FUNCTIONS
###################
plot_rates_model_fit <- function(data, model, mean_temp_k) {
  nd <- data |>
    dplyr::group_by(site) |>
    dplyr::reframe(
      temp_kelvin = seq(min(temp_kelvin), max(temp_kelvin), length.out = 50),
      inv_kt = calc_inv_kt(temp_kelvin, .env$mean_temp_k)
    ) |>
    dplyr::mutate(boltzmann_k =  8.62e-5)
  tp <- cbind(nd, fitted(model, newdata = nd))
  pd <- data.frame(x = c(nd$inv_kt, rev(nd$inv_kt)),
                   y = c(tp$Q2.5, rev(tp$Q97.5)),
                   site = c(tp$site, rev(tp$site)))
  ggplot() +
    geom_polygon(data = pd, mapping = aes(x = x, y = y, fill = site),
                 alpha = 0.5) +
    geom_line(data = tp, mapping = aes(x = inv_kt, y = Estimate, colour = site),
              lwd = 1.2, linetype = 2) +
    geom_point(data = data, size = 2,
               mapping = aes(y = ln_rates, x = inv_kt, colour = site)) +
    labs(x = substitute("Inverse temperature (eV"^-1 * ")"), y = "log Rate",
         colour = "Site", fill = "Site") +
    theme_classic() +
    theme(axis.text = element_text(size = 10),
          axis.title = element_text(size = 15))
}

plot_ppchecks <- function(model, file_out) {
  a <- brms::pp_check(model, type = "scatter_avg")
  b <- brms::pp_check(model, type = "stat_2d")
  c <- brms::pp_check(model, type = "dens_overlay", ndraws = 300)
  a + b + c
}

##############
# RUN THE CODE
##############
site_pars <- data.frame(
  site = letters[1:4], bots = seq(0.5, 3, length.out = 4), er = rep(0.65, 4),
  ei = rep(4, 4), topt = 30:33 + 273.15
)
# check parameter space for erprime values for setting priors:
# -log(site_pars$ei / site_pars$er - 1)
# check parameter space for toptprime values for setting priors:
# plogis((site_pars$topt - 295) / 30)
temp_kelvin <- 20:40 + 273.15
mean_temp_k <- mean(temp_kelvin)
npp_site_a <- schoolfield(site_pars[1, ], temp_kelvin, mean_temp_k)
npp_site_b <- schoolfield(site_pars[2, ], temp_kelvin, mean_temp_k)
npp_site_c <- schoolfield(site_pars[3, ], temp_kelvin, mean_temp_k)
npp_site_d <- schoolfield(site_pars[4, ], temp_kelvin, mean_temp_k)
# add some error to each curve
set.seed(10)
npp_data <- data.frame(
  site = rep(letters[1:4], each = 21),
  npp = c(npp_site_a, npp_site_b, npp_site_c, npp_site_d) + rnorm(84, 0, 0.02),
  temp_kelvin = rep(temp_kelvin, 4)
) |>
  dplyr::mutate(
    ln_rates = log(npp), inv_kt = calc_inv_kt(temp_kelvin, .env$mean_temp_k)
  )
# plot simulated data
ggplot(data = npp_data) +
  geom_point(mapping = aes(x = temp_kelvin, y = npp, colour = site))
ggplot(data = npp_data) +
  geom_point(mapping = aes(x = temp_kelvin, y = ln_rates, colour = site))
# fit model
rate_model <- run_rate_model(npp_data)
# explore model output
rate_model
# look at fits
plot_rates_model_fit(npp_data, rate_model, mean_temp_k)
# Plot parameter posterior distributions
plot(rate_model, nvariables = 7)
# Check posterior predictive checks
plot_ppchecks(rate_model)
# Make a summary table
make_summary_table(rate_model)
# is site b different from c in topt? Can be done with any pair, no issue with
# multiple comparisons
# Site C has higher optimum, as per `site_pars`
true_diff <- site_pars$topt[2] - site_pars$topt[3]
return_topt(rate_model) |>
  dplyr::mutate(diff_b_c = siteb - sitec) |>
  ggplot(data = _) +
    tidybayes::stat_halfeye(mapping = aes(x = diff_b_c), adjust = 2) +
    geom_vline(xintercept = 0, linetype = 2) +
    geom_vline(xintercept = true_diff, linetype = 2, colour = "tomato") +
    labs(title = "Difference in Topt (K)", subtitle = "Posterior distribution",
         x = "Site B - Site C", y = "Posterior density") +
    theme_classic()
