# Hello, world!
#
# This is an example function named 'hello'
# which prints 'Hello, world!'.
#
# You can learn more about package authoring with RStudio at:
#
#   https://r-pkgs.org
#
# Some useful keyboard shortcuts for package authoring:
#
#   Install Package:           'Ctrl + Shift + B'
#   Check Package:             'Ctrl + Shift + E'
#   Test Package:              'Ctrl + Shift + T'

#' Simple A Priori Lehr Approximation for Sample Size
#'
#' This function uses the proposed "simple" a priori equation to determine sample size for a two-tailed t-test with alpha level 0.05
#' and approximate power of 0.8. Larger outputs indicate power closer to 0.8, n>20 is generally between 0.79 and 0.81 power.
#' This test was designed for success/failure rate, but should work for any numeric random variable type
#'
#' @param control_success_rate the rate of success for the control group. Can also be the mean of the control group
#' @param test_success_rate the rate of success for the test group. Can also be the mean of the test group
#' @param pop_std The standard deviation of the experiment population. Defined specifically as: p*q where p = success rate of control group + success rate of test group all divided by 2, and q = 1-p.If you are using a different measure, a different standard deviation needs to be used.
#' @return Sample size for the desired test. Not rounded. Round up to be safe or if accuracy and precision are important.
#' @export
Lehr.Sample = function(control_success_rate, test_success_rate, pop_std) {
  return(16*(pop_std^2)/((control_success_rate-test_success_rate)^2))
}


#' Complex A Priori Approximation for Chi-Squared Test Sample Size
#'
#' This function uses the full equation for a priori sample size calculation provided by Lehr. This test was designed for success/failure rate, but should work for any numeric random variable type
#'
#' @param control_success_rate the rate of success for the control group. Can also be the mean of the control group
#' @param test_success_rate the rate of success for the test group. Can also be the mean of the test group
#' @param pop_std The standard deviation of the experiment population. Defined specifically as: p*q where p = success rate of control group + success rate of test group all divided by 2, and q = 1-p.If you are using a different measure, a different standard deviation needs to be used.
#' @param alpha The alpha level used to determine sample size. The confidence level is 1-alpha. Defaults to alpha = 0.05, 95% confidence
#' @param power The power level used to determine sample size. The beta level is 1-power. Defaults to power = 0.8, beta = 0.2. If beta is provided, beta will be used in place of power.
#' @param beta The beta level used to determine sample size. The power level is 1-beta. Defaults to NA. If it is provided, beta will overwrite power level.
#' @return Sample size for the desired test. Not rounded. Round up to be safe or if accuracy and precision are important.
#' @export
Chi.Sample = function(control_success_rate, test_success_rate, pop_std, alpha = 0.05, power = 0.8, beta = NA) {
  if (!is.null(beta)) {
    power = 1-beta
  }
  t1 = qnorm(alpha/2)*sqrt(2)*pop_std
  t2 = qnorm(power)*sqrt((control_success_rate*(1-control_success_rate)) + (test_success_rate*(1-test_success_rate)))
  t3 = (control_success_rate - test_success_rate)^2
  numerator = (t1-t2)^2
  return(numerator/t3)
}


#' Complex A Priori Approximation for T-Test Sample Size
#'
#' This function uses the full equation for a priori sample size calculation. Derivation can be found on wikipedia. Requires test and and control populations have same size.
#'
#' @param mean_diff The difference in calculated means of the populations.
#' @param std.diff The standard deviation of the difference in the population.
#' @param alpha The alpha level used to determine sample size. The confidence level is 1-alpha. Defaults to alpha = 0.05, 95% confidence
#' @param beta The beta level used to determine sample size. The power level is 1-beta. Defaults to NA. If it is provided, beta will overwrite power level.
#' @param tail How many tails to calculate on (1 or 2). If it is a two tailed test, the final output will be multiplied by 2. Defaults to 1.
#' @return Sample size for the desired test. Not rounded. Round up to be safe or if accuracy and precision are important.
#' @export
Ttest.Sample = function(mean_diff, std.diff, alpha=0.05, power=0.8, tail = 1) {
  if (tail == 2) {
    alpha = alpha/2
  }
  t1 = std.diff/mean_diff
  t2 = qnorm(1-alpha) + qnorm(power)
  if (tail == 2) {
    return(2*(t1*t2)^2)
  } else if (tail == 1) {
    return((t1*t2)^2)
  } else {
    stop('Tail value provided is not 1 or 2')
  }
}

#' Sample Analysis
#'
#' This function takes 2 dataframes and returns a set of numbers corresponding to what percentage of variables require that sample size or less for the desired test parameters.
#' Lehr, Chi, and Ttest can be specified for the specific calculation of sample size. Requires that the dataframes be the same dimensions and contain only numeric values.
#' Assumes that population standard deviation is not known and uses the control for those calculations instead.
#'
#' @param df_control The data(frame) for the control portion of experiment population
#' @param df_test The data(frame) for the test portion of the experiment population
#' @param type Either Lehr, Chi, or Ttest. Specifies calculation. Defaults to Lehr
#' @param spec_quant A specified quantile vector to calculate sample sizes based on. Defaults to "0, 0.25, 0.5, 0.75, 0.9, 0.95, 1"
#' @param ... Any parameters that may be required for specific calculations (alpha, beta, etc...)
#' @return A list of numbers corresponding to what percentage of variables require that sample size or less for the desired alpha, beta parameters.
#' @export
Samp.Analysis = function(df_control, df_test, type = 'Lehr', spec_quant = NA, ...) {
  if (nrow(df_control) != nrow(df_test) || ncol(df_control) != ncol(df_test)) {
    stop('Dimensions of the control and test dataframes are different. Please ensure the dimensions of test and control dataframes are equivalent')
  }
  controlmeans = colMeans(df_control)
  testmeans = colMeans(df_test)
  contvar = sapply(df_control, var)
  df_diff = df_control - df_test
  mean_diff_vec = colMeans(df_diff)
  var_diff_vec = sapply(df_diff, var)
  out_vec = c()
  if (type == 'Lehr' || type == 'lehr') {
    out_vec = Lehr.Sample(controlmeans, testmeans, sqrt(contvar))
  } else if (type == 'Chi' || type =='chi') {
    out_vec = Chi.Sample(controlmeans, testmeans, sqrt(contvar), ...)
  } else if (type == 'Ttest' || type == 'ttest') {
    out_vec = Ttest.Sample(mean_diff_vec, sqrt(var_diff_vec), ...)
  } else {
    stop('Provided type is invalid. Please choose \'Lehr\', \'Chi\', or \'Ttest\'')
  }
  quant_sort = c(0,0.25,0.5,0.75,0.9,0.95,1)
  if (!is.na(spec_quant)) {
    quant_sort = sort(c(spec_quant))
  }
  return(ceiling(quantile(out_vec, prob = quant_sort)))
}
