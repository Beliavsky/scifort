! SPDX-License-Identifier: MIT
program test_discrete_probability_c_api
    use, intrinsic :: iso_c_binding, only : c_size_t, c_int, c_loc, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, &
        ieee_positive_inf, ieee_negative_inf, ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_bernoulli, only : &
        bernoulli_pmf, &
        bernoulli_logpmf, &
        bernoulli_cdf, &
        bernoulli_sf, &
        bernoulli_logcdf, &
        bernoulli_logsf, &
        bernoulli_ppf, &
        bernoulli_isf
    use scifort_c_api_generated_bernoulli, only : &
        scifort_bernoulli_pmf_vec_f64, &
        scifort_bernoulli_pmf_elementwise_f64, &
        scifort_bernoulli_logpmf_f64, &
        scifort_bernoulli_logpmf_vec_f64, &
        scifort_bernoulli_logpmf_elementwise_f64, &
        scifort_bernoulli_cdf_vec_f64, &
        scifort_bernoulli_cdf_elementwise_f64, &
        scifort_bernoulli_sf_f64, &
        scifort_bernoulli_sf_vec_f64, &
        scifort_bernoulli_sf_elementwise_f64, &
        scifort_bernoulli_logcdf_f64, &
        scifort_bernoulli_logcdf_vec_f64, &
        scifort_bernoulli_logcdf_elementwise_f64, &
        scifort_bernoulli_logsf_f64, &
        scifort_bernoulli_logsf_vec_f64, &
        scifort_bernoulli_logsf_elementwise_f64, &
        scifort_bernoulli_ppf_vec_f64, &
        scifort_bernoulli_ppf_elementwise_f64, &
        scifort_bernoulli_isf_f64, &
        scifort_bernoulli_isf_vec_f64, &
        scifort_bernoulli_isf_elementwise_f64
    use scifort_poisson, only : &
        poisson_pmf, &
        poisson_logpmf, &
        poisson_cdf, &
        poisson_sf, &
        poisson_logcdf, &
        poisson_logsf, &
        poisson_ppf, &
        poisson_isf
    use scifort_c_api_generated_poisson, only : &
        scifort_poisson_pmf_vec_f64, &
        scifort_poisson_pmf_elementwise_f64, &
        scifort_poisson_logpmf_f64, &
        scifort_poisson_logpmf_vec_f64, &
        scifort_poisson_logpmf_elementwise_f64, &
        scifort_poisson_cdf_vec_f64, &
        scifort_poisson_cdf_elementwise_f64, &
        scifort_poisson_sf_f64, &
        scifort_poisson_sf_vec_f64, &
        scifort_poisson_sf_elementwise_f64, &
        scifort_poisson_logcdf_f64, &
        scifort_poisson_logcdf_vec_f64, &
        scifort_poisson_logcdf_elementwise_f64, &
        scifort_poisson_logsf_f64, &
        scifort_poisson_logsf_vec_f64, &
        scifort_poisson_logsf_elementwise_f64, &
        scifort_poisson_ppf_vec_f64, &
        scifort_poisson_ppf_elementwise_f64, &
        scifort_poisson_isf_f64, &
        scifort_poisson_isf_vec_f64, &
        scifort_poisson_isf_elementwise_f64
    use scifort_geometric, only : &
        geometric_pmf, &
        geometric_logpmf, &
        geometric_cdf, &
        geometric_sf, &
        geometric_logcdf, &
        geometric_logsf, &
        geometric_ppf, &
        geometric_isf
    use scifort_c_api_generated_geometric, only : &
        scifort_geometric_pmf_vec_f64, &
        scifort_geometric_pmf_elementwise_f64, &
        scifort_geometric_logpmf_f64, &
        scifort_geometric_logpmf_vec_f64, &
        scifort_geometric_logpmf_elementwise_f64, &
        scifort_geometric_cdf_vec_f64, &
        scifort_geometric_cdf_elementwise_f64, &
        scifort_geometric_sf_f64, &
        scifort_geometric_sf_vec_f64, &
        scifort_geometric_sf_elementwise_f64, &
        scifort_geometric_logcdf_f64, &
        scifort_geometric_logcdf_vec_f64, &
        scifort_geometric_logcdf_elementwise_f64, &
        scifort_geometric_logsf_f64, &
        scifort_geometric_logsf_vec_f64, &
        scifort_geometric_logsf_elementwise_f64, &
        scifort_geometric_ppf_vec_f64, &
        scifort_geometric_ppf_elementwise_f64, &
        scifort_geometric_isf_f64, &
        scifort_geometric_isf_vec_f64, &
        scifort_geometric_isf_elementwise_f64
    use scifort_binomial, only : &
        binomial_pmf, &
        binomial_logpmf, &
        binomial_cdf, &
        binomial_sf, &
        binomial_logcdf, &
        binomial_logsf, &
        binomial_ppf, &
        binomial_isf
    use scifort_c_api_generated_binomial, only : &
        scifort_binomial_pmf_vec_f64, &
        scifort_binomial_pmf_elementwise_f64, &
        scifort_binomial_logpmf_f64, &
        scifort_binomial_logpmf_vec_f64, &
        scifort_binomial_logpmf_elementwise_f64, &
        scifort_binomial_cdf_vec_f64, &
        scifort_binomial_cdf_elementwise_f64, &
        scifort_binomial_sf_f64, &
        scifort_binomial_sf_vec_f64, &
        scifort_binomial_sf_elementwise_f64, &
        scifort_binomial_logcdf_f64, &
        scifort_binomial_logcdf_vec_f64, &
        scifort_binomial_logcdf_elementwise_f64, &
        scifort_binomial_logsf_f64, &
        scifort_binomial_logsf_vec_f64, &
        scifort_binomial_logsf_elementwise_f64, &
        scifort_binomial_ppf_vec_f64, &
        scifort_binomial_ppf_elementwise_f64, &
        scifort_binomial_isf_f64, &
        scifort_binomial_isf_vec_f64, &
        scifort_binomial_isf_elementwise_f64
    use scifort_negative_binomial, only : &
        negative_binomial_pmf, &
        negative_binomial_logpmf, &
        negative_binomial_cdf, &
        negative_binomial_sf, &
        negative_binomial_logcdf, &
        negative_binomial_logsf, &
        negative_binomial_ppf, &
        negative_binomial_isf
    use scifort_c_api_generated_negative_binomial, only : &
        scifort_negative_binomial_pmf_vec_f64, &
        scifort_negative_binomial_pmf_elementwise_f64, &
        scifort_negative_binomial_logpmf_f64, &
        scifort_negative_binomial_logpmf_vec_f64, &
        scifort_negative_binomial_logpmf_elementwise_f64, &
        scifort_negative_binomial_cdf_vec_f64, &
        scifort_negative_binomial_cdf_elementwise_f64, &
        scifort_negative_binomial_sf_f64, &
        scifort_negative_binomial_sf_vec_f64, &
        scifort_negative_binomial_sf_elementwise_f64, &
        scifort_negative_binomial_logcdf_f64, &
        scifort_negative_binomial_logcdf_vec_f64, &
        scifort_negative_binomial_logcdf_elementwise_f64, &
        scifort_negative_binomial_logsf_f64, &
        scifort_negative_binomial_logsf_vec_f64, &
        scifort_negative_binomial_logsf_elementwise_f64, &
        scifort_negative_binomial_ppf_vec_f64, &
        scifort_negative_binomial_ppf_elementwise_f64, &
        scifort_negative_binomial_isf_f64, &
        scifort_negative_binomial_isf_vec_f64, &
        scifort_negative_binomial_isf_elementwise_f64
    use scifort_randint, only : &
        randint_pmf, &
        randint_logpmf, &
        randint_cdf, &
        randint_sf, &
        randint_logcdf, &
        randint_logsf, &
        randint_ppf, &
        randint_isf
    use scifort_c_api_generated_randint, only : &
        scifort_randint_pmf_vec_f64, &
        scifort_randint_pmf_elementwise_f64, &
        scifort_randint_logpmf_f64, &
        scifort_randint_logpmf_vec_f64, &
        scifort_randint_logpmf_elementwise_f64, &
        scifort_randint_cdf_vec_f64, &
        scifort_randint_cdf_elementwise_f64, &
        scifort_randint_sf_f64, &
        scifort_randint_sf_vec_f64, &
        scifort_randint_sf_elementwise_f64, &
        scifort_randint_logcdf_f64, &
        scifort_randint_logcdf_vec_f64, &
        scifort_randint_logcdf_elementwise_f64, &
        scifort_randint_logsf_f64, &
        scifort_randint_logsf_vec_f64, &
        scifort_randint_logsf_elementwise_f64, &
        scifort_randint_ppf_vec_f64, &
        scifort_randint_ppf_elementwise_f64, &
        scifort_randint_isf_f64, &
        scifort_randint_isf_vec_f64, &
        scifort_randint_isf_elementwise_f64
    use scifort_planck, only : &
        planck_pmf, &
        planck_logpmf, &
        planck_cdf, &
        planck_sf, &
        planck_logcdf, &
        planck_logsf, &
        planck_ppf, &
        planck_isf
    use scifort_c_api_generated_planck, only : &
        scifort_planck_pmf_vec_f64, &
        scifort_planck_pmf_elementwise_f64, &
        scifort_planck_logpmf_f64, &
        scifort_planck_logpmf_vec_f64, &
        scifort_planck_logpmf_elementwise_f64, &
        scifort_planck_cdf_vec_f64, &
        scifort_planck_cdf_elementwise_f64, &
        scifort_planck_sf_f64, &
        scifort_planck_sf_vec_f64, &
        scifort_planck_sf_elementwise_f64, &
        scifort_planck_logcdf_f64, &
        scifort_planck_logcdf_vec_f64, &
        scifort_planck_logcdf_elementwise_f64, &
        scifort_planck_logsf_f64, &
        scifort_planck_logsf_vec_f64, &
        scifort_planck_logsf_elementwise_f64, &
        scifort_planck_ppf_vec_f64, &
        scifort_planck_ppf_elementwise_f64, &
        scifort_planck_isf_f64, &
        scifort_planck_isf_vec_f64, &
        scifort_planck_isf_elementwise_f64
    use scifort_dlaplace, only : &
        dlaplace_pmf, &
        dlaplace_logpmf, &
        dlaplace_cdf, &
        dlaplace_sf, &
        dlaplace_logcdf, &
        dlaplace_logsf, &
        dlaplace_ppf, &
        dlaplace_isf
    use scifort_c_api_generated_dlaplace, only : &
        scifort_dlaplace_pmf_vec_f64, &
        scifort_dlaplace_pmf_elementwise_f64, &
        scifort_dlaplace_logpmf_f64, &
        scifort_dlaplace_logpmf_vec_f64, &
        scifort_dlaplace_logpmf_elementwise_f64, &
        scifort_dlaplace_cdf_vec_f64, &
        scifort_dlaplace_cdf_elementwise_f64, &
        scifort_dlaplace_sf_f64, &
        scifort_dlaplace_sf_vec_f64, &
        scifort_dlaplace_sf_elementwise_f64, &
        scifort_dlaplace_logcdf_f64, &
        scifort_dlaplace_logcdf_vec_f64, &
        scifort_dlaplace_logcdf_elementwise_f64, &
        scifort_dlaplace_logsf_f64, &
        scifort_dlaplace_logsf_vec_f64, &
        scifort_dlaplace_logsf_elementwise_f64, &
        scifort_dlaplace_ppf_vec_f64, &
        scifort_dlaplace_ppf_elementwise_f64, &
        scifort_dlaplace_isf_f64, &
        scifort_dlaplace_isf_vec_f64, &
        scifort_dlaplace_isf_elementwise_f64
    use scifort_logser, only : &
        logser_pmf, &
        logser_logpmf, &
        logser_cdf, &
        logser_sf, &
        logser_logcdf, &
        logser_logsf, &
        logser_ppf, &
        logser_isf
    use scifort_c_api_generated_logser, only : &
        scifort_logser_pmf_vec_f64, &
        scifort_logser_pmf_elementwise_f64, &
        scifort_logser_logpmf_f64, &
        scifort_logser_logpmf_vec_f64, &
        scifort_logser_logpmf_elementwise_f64, &
        scifort_logser_cdf_vec_f64, &
        scifort_logser_cdf_elementwise_f64, &
        scifort_logser_sf_f64, &
        scifort_logser_sf_vec_f64, &
        scifort_logser_sf_elementwise_f64, &
        scifort_logser_logcdf_f64, &
        scifort_logser_logcdf_vec_f64, &
        scifort_logser_logcdf_elementwise_f64, &
        scifort_logser_logsf_f64, &
        scifort_logser_logsf_vec_f64, &
        scifort_logser_logsf_elementwise_f64, &
        scifort_logser_ppf_vec_f64, &
        scifort_logser_ppf_elementwise_f64, &
        scifort_logser_isf_f64, &
        scifort_logser_isf_vec_f64, &
        scifort_logser_isf_elementwise_f64
    use scifort_betabinom, only : &
        betabinom_pmf, &
        betabinom_logpmf, &
        betabinom_cdf, &
        betabinom_sf, &
        betabinom_logcdf, &
        betabinom_logsf, &
        betabinom_ppf, &
        betabinom_isf
    use scifort_c_api_generated_betabinom, only : &
        scifort_betabinom_pmf_vec_f64, &
        scifort_betabinom_pmf_elementwise_f64, &
        scifort_betabinom_logpmf_f64, &
        scifort_betabinom_logpmf_vec_f64, &
        scifort_betabinom_logpmf_elementwise_f64, &
        scifort_betabinom_cdf_vec_f64, &
        scifort_betabinom_cdf_elementwise_f64, &
        scifort_betabinom_sf_f64, &
        scifort_betabinom_sf_vec_f64, &
        scifort_betabinom_sf_elementwise_f64, &
        scifort_betabinom_logcdf_f64, &
        scifort_betabinom_logcdf_vec_f64, &
        scifort_betabinom_logcdf_elementwise_f64, &
        scifort_betabinom_logsf_f64, &
        scifort_betabinom_logsf_vec_f64, &
        scifort_betabinom_logsf_elementwise_f64, &
        scifort_betabinom_ppf_vec_f64, &
        scifort_betabinom_ppf_elementwise_f64, &
        scifort_betabinom_isf_f64, &
        scifort_betabinom_isf_vec_f64, &
        scifort_betabinom_isf_elementwise_f64
    use scifort_hypergeom, only : &
        hypergeom_pmf, &
        hypergeom_logpmf, &
        hypergeom_cdf, &
        hypergeom_sf, &
        hypergeom_logcdf, &
        hypergeom_logsf, &
        hypergeom_ppf, &
        hypergeom_isf
    use scifort_c_api_generated_hypergeom, only : &
        scifort_hypergeom_pmf_vec_f64, &
        scifort_hypergeom_pmf_elementwise_f64, &
        scifort_hypergeom_logpmf_f64, &
        scifort_hypergeom_logpmf_vec_f64, &
        scifort_hypergeom_logpmf_elementwise_f64, &
        scifort_hypergeom_cdf_vec_f64, &
        scifort_hypergeom_cdf_elementwise_f64, &
        scifort_hypergeom_sf_f64, &
        scifort_hypergeom_sf_vec_f64, &
        scifort_hypergeom_sf_elementwise_f64, &
        scifort_hypergeom_logcdf_f64, &
        scifort_hypergeom_logcdf_vec_f64, &
        scifort_hypergeom_logcdf_elementwise_f64, &
        scifort_hypergeom_logsf_f64, &
        scifort_hypergeom_logsf_vec_f64, &
        scifort_hypergeom_logsf_elementwise_f64, &
        scifort_hypergeom_ppf_vec_f64, &
        scifort_hypergeom_ppf_elementwise_f64, &
        scifort_hypergeom_isf_f64, &
        scifort_hypergeom_isf_vec_f64, &
        scifort_hypergeom_isf_elementwise_f64
    use scifort_nhypergeom, only : &
        nhypergeom_pmf, &
        nhypergeom_logpmf, &
        nhypergeom_cdf, &
        nhypergeom_sf, &
        nhypergeom_logcdf, &
        nhypergeom_logsf, &
        nhypergeom_ppf, &
        nhypergeom_isf
    use scifort_c_api_generated_nhypergeom, only : &
        scifort_nhypergeom_pmf_vec_f64, &
        scifort_nhypergeom_pmf_elementwise_f64, &
        scifort_nhypergeom_logpmf_f64, &
        scifort_nhypergeom_logpmf_vec_f64, &
        scifort_nhypergeom_logpmf_elementwise_f64, &
        scifort_nhypergeom_cdf_vec_f64, &
        scifort_nhypergeom_cdf_elementwise_f64, &
        scifort_nhypergeom_sf_f64, &
        scifort_nhypergeom_sf_vec_f64, &
        scifort_nhypergeom_sf_elementwise_f64, &
        scifort_nhypergeom_logcdf_f64, &
        scifort_nhypergeom_logcdf_vec_f64, &
        scifort_nhypergeom_logcdf_elementwise_f64, &
        scifort_nhypergeom_logsf_f64, &
        scifort_nhypergeom_logsf_vec_f64, &
        scifort_nhypergeom_logsf_elementwise_f64, &
        scifort_nhypergeom_ppf_vec_f64, &
        scifort_nhypergeom_ppf_elementwise_f64, &
        scifort_nhypergeom_isf_f64, &
        scifort_nhypergeom_isf_vec_f64, &
        scifort_nhypergeom_isf_elementwise_f64
    use scifort_boltzmann, only : &
        boltzmann_pmf, &
        boltzmann_logpmf, &
        boltzmann_cdf, &
        boltzmann_sf, &
        boltzmann_logcdf, &
        boltzmann_logsf, &
        boltzmann_ppf, &
        boltzmann_isf
    use scifort_c_api_generated_boltzmann, only : &
        scifort_boltzmann_pmf_vec_f64, &
        scifort_boltzmann_pmf_elementwise_f64, &
        scifort_boltzmann_logpmf_f64, &
        scifort_boltzmann_logpmf_vec_f64, &
        scifort_boltzmann_logpmf_elementwise_f64, &
        scifort_boltzmann_cdf_vec_f64, &
        scifort_boltzmann_cdf_elementwise_f64, &
        scifort_boltzmann_sf_f64, &
        scifort_boltzmann_sf_vec_f64, &
        scifort_boltzmann_sf_elementwise_f64, &
        scifort_boltzmann_logcdf_f64, &
        scifort_boltzmann_logcdf_vec_f64, &
        scifort_boltzmann_logcdf_elementwise_f64, &
        scifort_boltzmann_logsf_f64, &
        scifort_boltzmann_logsf_vec_f64, &
        scifort_boltzmann_logsf_elementwise_f64, &
        scifort_boltzmann_ppf_vec_f64, &
        scifort_boltzmann_ppf_elementwise_f64, &
        scifort_boltzmann_isf_f64, &
        scifort_boltzmann_isf_vec_f64, &
        scifort_boltzmann_isf_elementwise_f64
    use scifort_betanbinom, only : &
        betanbinom_pmf, &
        betanbinom_logpmf, &
        betanbinom_cdf, &
        betanbinom_sf, &
        betanbinom_logcdf, &
        betanbinom_logsf, &
        betanbinom_ppf, &
        betanbinom_isf
    use scifort_c_api_generated_betanbinom, only : &
        scifort_betanbinom_pmf_vec_f64, &
        scifort_betanbinom_pmf_elementwise_f64, &
        scifort_betanbinom_logpmf_f64, &
        scifort_betanbinom_logpmf_vec_f64, &
        scifort_betanbinom_logpmf_elementwise_f64, &
        scifort_betanbinom_cdf_vec_f64, &
        scifort_betanbinom_cdf_elementwise_f64, &
        scifort_betanbinom_sf_f64, &
        scifort_betanbinom_sf_vec_f64, &
        scifort_betanbinom_sf_elementwise_f64, &
        scifort_betanbinom_logcdf_f64, &
        scifort_betanbinom_logcdf_vec_f64, &
        scifort_betanbinom_logcdf_elementwise_f64, &
        scifort_betanbinom_logsf_f64, &
        scifort_betanbinom_logsf_vec_f64, &
        scifort_betanbinom_logsf_elementwise_f64, &
        scifort_betanbinom_ppf_vec_f64, &
        scifort_betanbinom_ppf_elementwise_f64, &
        scifort_betanbinom_isf_f64, &
        scifort_betanbinom_isf_vec_f64, &
        scifort_betanbinom_isf_elementwise_f64
    use scifort_yulesimon, only : &
        yulesimon_pmf, &
        yulesimon_logpmf, &
        yulesimon_cdf, &
        yulesimon_sf, &
        yulesimon_logcdf, &
        yulesimon_logsf, &
        yulesimon_ppf, &
        yulesimon_isf
    use scifort_c_api_generated_yulesimon, only : &
        scifort_yulesimon_pmf_vec_f64, &
        scifort_yulesimon_pmf_elementwise_f64, &
        scifort_yulesimon_logpmf_f64, &
        scifort_yulesimon_logpmf_vec_f64, &
        scifort_yulesimon_logpmf_elementwise_f64, &
        scifort_yulesimon_cdf_vec_f64, &
        scifort_yulesimon_cdf_elementwise_f64, &
        scifort_yulesimon_sf_f64, &
        scifort_yulesimon_sf_vec_f64, &
        scifort_yulesimon_sf_elementwise_f64, &
        scifort_yulesimon_logcdf_f64, &
        scifort_yulesimon_logcdf_vec_f64, &
        scifort_yulesimon_logcdf_elementwise_f64, &
        scifort_yulesimon_logsf_f64, &
        scifort_yulesimon_logsf_vec_f64, &
        scifort_yulesimon_logsf_elementwise_f64, &
        scifort_yulesimon_ppf_vec_f64, &
        scifort_yulesimon_ppf_elementwise_f64, &
        scifort_yulesimon_isf_f64, &
        scifort_yulesimon_isf_vec_f64, &
        scifort_yulesimon_isf_elementwise_f64
    use scifort_zipf, only : &
        zipf_pmf, &
        zipf_logpmf, &
        zipf_cdf, &
        zipf_sf, &
        zipf_logcdf, &
        zipf_logsf, &
        zipf_ppf, &
        zipf_isf
    use scifort_c_api_generated_zipf, only : &
        scifort_zipf_pmf_vec_f64, &
        scifort_zipf_pmf_elementwise_f64, &
        scifort_zipf_logpmf_f64, &
        scifort_zipf_logpmf_vec_f64, &
        scifort_zipf_logpmf_elementwise_f64, &
        scifort_zipf_cdf_vec_f64, &
        scifort_zipf_cdf_elementwise_f64, &
        scifort_zipf_sf_f64, &
        scifort_zipf_sf_vec_f64, &
        scifort_zipf_sf_elementwise_f64, &
        scifort_zipf_logcdf_f64, &
        scifort_zipf_logcdf_vec_f64, &
        scifort_zipf_logcdf_elementwise_f64, &
        scifort_zipf_logsf_f64, &
        scifort_zipf_logsf_vec_f64, &
        scifort_zipf_logsf_elementwise_f64, &
        scifort_zipf_ppf_vec_f64, &
        scifort_zipf_ppf_elementwise_f64, &
        scifort_zipf_isf_f64, &
        scifort_zipf_isf_vec_f64, &
        scifort_zipf_isf_elementwise_f64
    use scifort_zipfian, only : &
        zipfian_pmf, &
        zipfian_logpmf, &
        zipfian_cdf, &
        zipfian_sf, &
        zipfian_logcdf, &
        zipfian_logsf, &
        zipfian_ppf, &
        zipfian_isf
    use scifort_c_api_generated_zipfian, only : &
        scifort_zipfian_pmf_vec_f64, &
        scifort_zipfian_pmf_elementwise_f64, &
        scifort_zipfian_logpmf_f64, &
        scifort_zipfian_logpmf_vec_f64, &
        scifort_zipfian_logpmf_elementwise_f64, &
        scifort_zipfian_cdf_vec_f64, &
        scifort_zipfian_cdf_elementwise_f64, &
        scifort_zipfian_sf_f64, &
        scifort_zipfian_sf_vec_f64, &
        scifort_zipfian_sf_elementwise_f64, &
        scifort_zipfian_logcdf_f64, &
        scifort_zipfian_logcdf_vec_f64, &
        scifort_zipfian_logcdf_elementwise_f64, &
        scifort_zipfian_logsf_f64, &
        scifort_zipfian_logsf_vec_f64, &
        scifort_zipfian_logsf_elementwise_f64, &
        scifort_zipfian_ppf_vec_f64, &
        scifort_zipfian_ppf_elementwise_f64, &
        scifort_zipfian_isf_f64, &
        scifort_zipfian_isf_vec_f64, &
        scifort_zipfian_isf_elementwise_f64
    use scifort_skellam, only : &
        skellam_pmf, &
        skellam_logpmf, &
        skellam_cdf, &
        skellam_sf, &
        skellam_logcdf, &
        skellam_logsf, &
        skellam_ppf, &
        skellam_isf
    use scifort_c_api_generated_skellam, only : &
        scifort_skellam_pmf_vec_f64, &
        scifort_skellam_pmf_elementwise_f64, &
        scifort_skellam_logpmf_f64, &
        scifort_skellam_logpmf_vec_f64, &
        scifort_skellam_logpmf_elementwise_f64, &
        scifort_skellam_cdf_vec_f64, &
        scifort_skellam_cdf_elementwise_f64, &
        scifort_skellam_sf_f64, &
        scifort_skellam_sf_vec_f64, &
        scifort_skellam_sf_elementwise_f64, &
        scifort_skellam_logcdf_f64, &
        scifort_skellam_logcdf_vec_f64, &
        scifort_skellam_logcdf_elementwise_f64, &
        scifort_skellam_logsf_f64, &
        scifort_skellam_logsf_vec_f64, &
        scifort_skellam_logsf_elementwise_f64, &
        scifort_skellam_ppf_vec_f64, &
        scifort_skellam_ppf_elementwise_f64, &
        scifort_skellam_isf_f64, &
        scifort_skellam_isf_vec_f64, &
        scifort_skellam_isf_elementwise_f64
    use scifort_nchypergeom_fisher, only : &
        nchypergeom_fisher_pmf, &
        nchypergeom_fisher_logpmf, &
        nchypergeom_fisher_cdf, &
        nchypergeom_fisher_sf, &
        nchypergeom_fisher_logcdf, &
        nchypergeom_fisher_logsf, &
        nchypergeom_fisher_ppf, &
        nchypergeom_fisher_isf
    use scifort_c_api_generated_nchypergeom_fisher, only : &
        scifort_nchypergeom_fisher_pmf_vec_f64, &
        scifort_nchypergeom_fisher_pmf_elementwise_f64, &
        scifort_nchypergeom_fisher_logpmf_f64, &
        scifort_nchypergeom_fisher_logpmf_vec_f64, &
        scifort_nchypergeom_fisher_logpmf_elementwise_f64, &
        scifort_nchypergeom_fisher_cdf_vec_f64, &
        scifort_nchypergeom_fisher_cdf_elementwise_f64, &
        scifort_nchypergeom_fisher_sf_f64, &
        scifort_nchypergeom_fisher_sf_vec_f64, &
        scifort_nchypergeom_fisher_sf_elementwise_f64, &
        scifort_nchypergeom_fisher_logcdf_f64, &
        scifort_nchypergeom_fisher_logcdf_vec_f64, &
        scifort_nchypergeom_fisher_logcdf_elementwise_f64, &
        scifort_nchypergeom_fisher_logsf_f64, &
        scifort_nchypergeom_fisher_logsf_vec_f64, &
        scifort_nchypergeom_fisher_logsf_elementwise_f64, &
        scifort_nchypergeom_fisher_ppf_vec_f64, &
        scifort_nchypergeom_fisher_ppf_elementwise_f64, &
        scifort_nchypergeom_fisher_isf_f64, &
        scifort_nchypergeom_fisher_isf_vec_f64, &
        scifort_nchypergeom_fisher_isf_elementwise_f64
    use scifort_nchypergeom_wallenius, only : &
        nchypergeom_wallenius_pmf, &
        nchypergeom_wallenius_logpmf, &
        nchypergeom_wallenius_cdf, &
        nchypergeom_wallenius_sf, &
        nchypergeom_wallenius_logcdf, &
        nchypergeom_wallenius_logsf, &
        nchypergeom_wallenius_ppf, &
        nchypergeom_wallenius_isf
    use scifort_c_api_generated_nchypergeom_wallenius, only : &
        scifort_nchypergeom_wallenius_pmf_vec_f64, &
        scifort_nchypergeom_wallenius_pmf_elementwise_f64, &
        scifort_nchypergeom_wallenius_logpmf_f64, &
        scifort_nchypergeom_wallenius_logpmf_vec_f64, &
        scifort_nchypergeom_wallenius_logpmf_elementwise_f64, &
        scifort_nchypergeom_wallenius_cdf_vec_f64, &
        scifort_nchypergeom_wallenius_cdf_elementwise_f64, &
        scifort_nchypergeom_wallenius_sf_f64, &
        scifort_nchypergeom_wallenius_sf_vec_f64, &
        scifort_nchypergeom_wallenius_sf_elementwise_f64, &
        scifort_nchypergeom_wallenius_logcdf_f64, &
        scifort_nchypergeom_wallenius_logcdf_vec_f64, &
        scifort_nchypergeom_wallenius_logcdf_elementwise_f64, &
        scifort_nchypergeom_wallenius_logsf_f64, &
        scifort_nchypergeom_wallenius_logsf_vec_f64, &
        scifort_nchypergeom_wallenius_logsf_elementwise_f64, &
        scifort_nchypergeom_wallenius_ppf_vec_f64, &
        scifort_nchypergeom_wallenius_ppf_elementwise_f64, &
        scifort_nchypergeom_wallenius_isf_f64, &
        scifort_nchypergeom_wallenius_isf_vec_f64, &
        scifort_nchypergeom_wallenius_isf_elementwise_f64
    implicit none
    interface
        function scifort_bernoulli_pmf_f64(k, p, loc) result(y) &
            bind(c,name="scifort_bernoulli_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: p !! probability of success in [0, 1]
            real(c_double), value, intent(in) :: loc !! shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_bernoulli_pmf_f64
        function scifort_bernoulli_cdf_f64(k, p, loc) result(y) &
            bind(c,name="scifort_bernoulli_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: p !! probability of success in [0, 1]
            real(c_double), value, intent(in) :: loc !! shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_bernoulli_cdf_f64
        function scifort_bernoulli_ppf_f64(q, p, loc) result(y) &
            bind(c,name="scifort_bernoulli_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: p !! probability of success in [0, 1]
            real(c_double), value, intent(in) :: loc !! shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_bernoulli_ppf_f64
        function scifort_poisson_pmf_f64(k, mu, loc) result(y) &
            bind(c,name="scifort_poisson_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: mu !! mean, >= 0
            real(c_double), value, intent(in) :: loc !! integer shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_poisson_pmf_f64
        function scifort_poisson_cdf_f64(k, mu, loc) result(y) &
            bind(c,name="scifort_poisson_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: mu !! mean, >= 0
            real(c_double), value, intent(in) :: loc !! integer shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_poisson_cdf_f64
        function scifort_poisson_ppf_f64(q, mu, loc) result(y) &
            bind(c,name="scifort_poisson_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: mu !! mean, >= 0
            real(c_double), value, intent(in) :: loc !! integer shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_poisson_ppf_f64
        function scifort_geometric_pmf_f64(k, p, loc) result(y) &
            bind(c,name="scifort_geometric_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: p !! success probability in (0, 1]
            real(c_double), value, intent(in) :: loc !! shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_geometric_pmf_f64
        function scifort_geometric_cdf_f64(k, p, loc) result(y) &
            bind(c,name="scifort_geometric_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: p !! success probability in (0, 1]
            real(c_double), value, intent(in) :: loc !! shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_geometric_cdf_f64
        function scifort_geometric_ppf_f64(q, p, loc) result(y) &
            bind(c,name="scifort_geometric_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: p !! success probability in (0, 1]
            real(c_double), value, intent(in) :: loc !! shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_geometric_ppf_f64
        function scifort_binomial_pmf_f64(k, n, p, loc) result(y) &
            bind(c,name="scifort_binomial_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: n !! number of trials, a nonnegative integer
            real(c_double), value, intent(in) :: p !! success probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! integer shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_binomial_pmf_f64
        function scifort_binomial_cdf_f64(k, n, p, loc) result(y) &
            bind(c,name="scifort_binomial_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: n !! number of trials, a nonnegative integer
            real(c_double), value, intent(in) :: p !! success probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! integer shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_binomial_cdf_f64
        function scifort_binomial_ppf_f64(q, n, p, loc) result(y) &
            bind(c,name="scifort_binomial_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: n !! number of trials, a nonnegative integer
            real(c_double), value, intent(in) :: p !! success probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! integer shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_binomial_ppf_f64
        function scifort_negative_binomial_pmf_f64(k, n, p, loc) result(y) &
            bind(c,name="scifort_negative_binomial_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: n !! required successes, finite and > 0
            real(c_double), value, intent(in) :: p !! success probability in (0, 1]
            real(c_double), value, intent(in) :: loc !! shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_negative_binomial_pmf_f64
        function scifort_negative_binomial_cdf_f64(k, n, p, loc) result(y) &
            bind(c,name="scifort_negative_binomial_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: n !! required successes, finite and > 0
            real(c_double), value, intent(in) :: p !! success probability in (0, 1]
            real(c_double), value, intent(in) :: loc !! shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_negative_binomial_cdf_f64
        function scifort_negative_binomial_ppf_f64(q, n, p, loc) result(y) &
            bind(c,name="scifort_negative_binomial_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: n !! required successes, finite and > 0
            real(c_double), value, intent(in) :: p !! success probability in (0, 1]
            real(c_double), value, intent(in) :: loc !! shift of the support required at this boundary
            real(c_double) :: y
        end function scifort_negative_binomial_ppf_f64
        function scifort_randint_pmf_f64(k, low, high, loc) result(y) &
            bind(c,name="scifort_randint_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: low !! integer lower shape bound, inclusive
            real(c_double), value, intent(in) :: high !! integer upper shape bound, exclusive and > low
            real(c_double), value, intent(in) :: loc !! real support shift required at this boundary
            real(c_double) :: y
        end function scifort_randint_pmf_f64
        function scifort_randint_cdf_f64(k, low, high, loc) result(y) &
            bind(c,name="scifort_randint_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: low !! integer lower shape bound, inclusive
            real(c_double), value, intent(in) :: high !! integer upper shape bound, exclusive and > low
            real(c_double), value, intent(in) :: loc !! real support shift required at this boundary
            real(c_double) :: y
        end function scifort_randint_cdf_f64
        function scifort_randint_ppf_f64(q, low, high, loc) result(y) &
            bind(c,name="scifort_randint_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: low !! integer lower shape bound, inclusive
            real(c_double), value, intent(in) :: high !! integer upper shape bound, exclusive and > low
            real(c_double), value, intent(in) :: loc !! real support shift required at this boundary
            real(c_double) :: y
        end function scifort_randint_ppf_f64
        function scifort_planck_pmf_f64(k, lambda_, loc) result(y) &
            bind(c,name="scifort_planck_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: lambda_ !! positive exponential rate
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_planck_pmf_f64
        function scifort_planck_cdf_f64(k, lambda_, loc) result(y) &
            bind(c,name="scifort_planck_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: lambda_ !! positive exponential rate
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_planck_cdf_f64
        function scifort_planck_ppf_f64(q, lambda_, loc) result(y) &
            bind(c,name="scifort_planck_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: lambda_ !! positive exponential rate
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_planck_ppf_f64
        function scifort_dlaplace_pmf_f64(k, a, loc) result(y) &
            bind(c,name="scifort_dlaplace_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: a !! positive concentration/rate parameter
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_dlaplace_pmf_f64
        function scifort_dlaplace_cdf_f64(k, a, loc) result(y) &
            bind(c,name="scifort_dlaplace_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: a !! positive concentration/rate parameter
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_dlaplace_cdf_f64
        function scifort_dlaplace_ppf_f64(q, a, loc) result(y) &
            bind(c,name="scifort_dlaplace_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! positive concentration/rate parameter
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_dlaplace_ppf_f64
        function scifort_logser_pmf_f64(k, p, loc) result(y) &
            bind(c,name="scifort_logser_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: p !! probability parameter strictly between 0 and 1
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_logser_pmf_f64
        function scifort_logser_cdf_f64(k, p, loc) result(y) &
            bind(c,name="scifort_logser_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: p !! probability parameter strictly between 0 and 1
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_logser_cdf_f64
        function scifort_logser_ppf_f64(q, p, loc) result(y) &
            bind(c,name="scifort_logser_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: p !! probability parameter strictly between 0 and 1
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_logser_ppf_f64
        function scifort_betabinom_pmf_f64(k, n, a, b, loc) result(y) &
            bind(c,name="scifort_betabinom_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: n !! nonnegative integer number of trials
            real(c_double), value, intent(in) :: a !! positive first beta shape
            real(c_double), value, intent(in) :: b !! positive second beta shape
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_betabinom_pmf_f64
        function scifort_betabinom_cdf_f64(k, n, a, b, loc) result(y) &
            bind(c,name="scifort_betabinom_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: n !! nonnegative integer number of trials
            real(c_double), value, intent(in) :: a !! positive first beta shape
            real(c_double), value, intent(in) :: b !! positive second beta shape
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_betabinom_cdf_f64
        function scifort_betabinom_ppf_f64(q, n, a, b, loc) result(y) &
            bind(c,name="scifort_betabinom_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: n !! nonnegative integer number of trials
            real(c_double), value, intent(in) :: a !! positive first beta shape
            real(c_double), value, intent(in) :: b !! positive second beta shape
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_betabinom_ppf_f64
        function scifort_hypergeom_pmf_f64(k, m, n, draws, loc) result(y) &
            bind(c,name="scifort_hypergeom_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: m !! positive integer population size
            real(c_double), value, intent(in) :: n !! integer number of Type-I objects in [0,m]
            real(c_double), value, intent(in) :: draws !! integer sample size in [0,m]
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_hypergeom_pmf_f64
        function scifort_hypergeom_cdf_f64(k, m, n, draws, loc) result(y) &
            bind(c,name="scifort_hypergeom_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: m !! positive integer population size
            real(c_double), value, intent(in) :: n !! integer number of Type-I objects in [0,m]
            real(c_double), value, intent(in) :: draws !! integer sample size in [0,m]
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_hypergeom_cdf_f64
        function scifort_hypergeom_ppf_f64(q, m, n, draws, loc) result(y) &
            bind(c,name="scifort_hypergeom_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: m !! positive integer population size
            real(c_double), value, intent(in) :: n !! integer number of Type-I objects in [0,m]
            real(c_double), value, intent(in) :: draws !! integer sample size in [0,m]
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_hypergeom_ppf_f64
        function scifort_nhypergeom_pmf_f64(k, m, n, r, loc) result(y) &
            bind(c,name="scifort_nhypergeom_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: m !! nonnegative integer population size
            real(c_double), value, intent(in) :: n !! integer number of successes
            real(c_double), value, intent(in) :: r !! integer failures required
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_nhypergeom_pmf_f64
        function scifort_nhypergeom_cdf_f64(k, m, n, r, loc) result(y) &
            bind(c,name="scifort_nhypergeom_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: m !! nonnegative integer population size
            real(c_double), value, intent(in) :: n !! integer number of successes
            real(c_double), value, intent(in) :: r !! integer failures required
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_nhypergeom_cdf_f64
        function scifort_nhypergeom_ppf_f64(q, m, n, r, loc) result(y) &
            bind(c,name="scifort_nhypergeom_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: m !! nonnegative integer population size
            real(c_double), value, intent(in) :: n !! integer number of successes
            real(c_double), value, intent(in) :: r !! integer failures required
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_nhypergeom_ppf_f64
        function scifort_boltzmann_pmf_f64(k, lambda_, n, loc) result(y) &
            bind(c,name="scifort_boltzmann_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: lambda_ !! positive exponential rate
            real(c_double), value, intent(in) :: n !! positive integer support size
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_boltzmann_pmf_f64
        function scifort_boltzmann_cdf_f64(k, lambda_, n, loc) result(y) &
            bind(c,name="scifort_boltzmann_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: lambda_ !! positive exponential rate
            real(c_double), value, intent(in) :: n !! positive integer support size
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_boltzmann_cdf_f64
        function scifort_boltzmann_ppf_f64(q, lambda_, n, loc) result(y) &
            bind(c,name="scifort_boltzmann_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: lambda_ !! positive exponential rate
            real(c_double), value, intent(in) :: n !! positive integer support size
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_boltzmann_ppf_f64
        function scifort_betanbinom_pmf_f64(k, n, a, b, loc) result(y) &
            bind(c,name="scifort_betanbinom_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: n !! positive integer success count
            real(c_double), value, intent(in) :: a !! positive first beta shape
            real(c_double), value, intent(in) :: b !! positive second beta shape
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_betanbinom_pmf_f64
        function scifort_betanbinom_cdf_f64(k, n, a, b, loc) result(y) &
            bind(c,name="scifort_betanbinom_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: n !! positive integer success count
            real(c_double), value, intent(in) :: a !! positive first beta shape
            real(c_double), value, intent(in) :: b !! positive second beta shape
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_betanbinom_cdf_f64
        function scifort_betanbinom_ppf_f64(q, n, a, b, loc) result(y) &
            bind(c,name="scifort_betanbinom_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: n !! positive integer success count
            real(c_double), value, intent(in) :: a !! positive first beta shape
            real(c_double), value, intent(in) :: b !! positive second beta shape
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_betanbinom_ppf_f64
        function scifort_yulesimon_pmf_f64(k, alpha, loc) result(y) &
            bind(c,name="scifort_yulesimon_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: alpha !! positive Yule-Simon shape
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_yulesimon_pmf_f64
        function scifort_yulesimon_cdf_f64(k, alpha, loc) result(y) &
            bind(c,name="scifort_yulesimon_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: alpha !! positive Yule-Simon shape
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_yulesimon_cdf_f64
        function scifort_yulesimon_ppf_f64(q, alpha, loc) result(y) &
            bind(c,name="scifort_yulesimon_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: alpha !! positive Yule-Simon shape
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_yulesimon_ppf_f64
        function scifort_zipf_pmf_f64(k, a, loc) result(y) &
            bind(c,name="scifort_zipf_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: a !! power exponent, strictly greater than one
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_zipf_pmf_f64
        function scifort_zipf_cdf_f64(k, a, loc) result(y) &
            bind(c,name="scifort_zipf_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: a !! power exponent, strictly greater than one
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_zipf_cdf_f64
        function scifort_zipf_ppf_f64(q, a, loc) result(y) &
            bind(c,name="scifort_zipf_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! power exponent, strictly greater than one
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_zipf_ppf_f64
        function scifort_zipfian_pmf_f64(k, a, n, loc) result(y) &
            bind(c,name="scifort_zipfian_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: a !! nonnegative power exponent
            real(c_double), value, intent(in) :: n !! positive integer upper support bound
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_zipfian_pmf_f64
        function scifort_zipfian_cdf_f64(k, a, n, loc) result(y) &
            bind(c,name="scifort_zipfian_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: a !! nonnegative power exponent
            real(c_double), value, intent(in) :: n !! positive integer upper support bound
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_zipfian_cdf_f64
        function scifort_zipfian_ppf_f64(q, a, n, loc) result(y) &
            bind(c,name="scifort_zipfian_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! nonnegative power exponent
            real(c_double), value, intent(in) :: n !! positive integer upper support bound
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_zipfian_ppf_f64
        function scifort_skellam_pmf_f64(k, mu1, mu2, loc) result(y) &
            bind(c,name="scifort_skellam_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: mu1 !! positive first Poisson mean
            real(c_double), value, intent(in) :: mu2 !! positive second Poisson mean
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_skellam_pmf_f64
        function scifort_skellam_cdf_f64(k, mu1, mu2, loc) result(y) &
            bind(c,name="scifort_skellam_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: mu1 !! positive first Poisson mean
            real(c_double), value, intent(in) :: mu2 !! positive second Poisson mean
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_skellam_cdf_f64
        function scifort_skellam_ppf_f64(q, mu1, mu2, loc) result(y) &
            bind(c,name="scifort_skellam_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: mu1 !! positive first Poisson mean
            real(c_double), value, intent(in) :: mu2 !! positive second Poisson mean
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_skellam_ppf_f64
        function scifort_nchypergeom_fisher_pmf_f64(k, m, n, draws, odds, loc) result(y) &
            bind(c,name="scifort_nchypergeom_fisher_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: m !! positive integer population size
            real(c_double), value, intent(in) :: n !! integer number of Type-I objects
            real(c_double), value, intent(in) :: draws !! integer sample size
            real(c_double), value, intent(in) :: odds !! strictly positive Type-I odds ratio
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_nchypergeom_fisher_pmf_f64
        function scifort_nchypergeom_fisher_cdf_f64(k, m, n, draws, odds, loc) result(y) &
            bind(c,name="scifort_nchypergeom_fisher_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: m !! positive integer population size
            real(c_double), value, intent(in) :: n !! integer number of Type-I objects
            real(c_double), value, intent(in) :: draws !! integer sample size
            real(c_double), value, intent(in) :: odds !! strictly positive Type-I odds ratio
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_nchypergeom_fisher_cdf_f64
        function scifort_nchypergeom_fisher_ppf_f64(q, m, n, draws, odds, loc) result(y) &
            bind(c,name="scifort_nchypergeom_fisher_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: m !! positive integer population size
            real(c_double), value, intent(in) :: n !! integer number of Type-I objects
            real(c_double), value, intent(in) :: draws !! integer sample size
            real(c_double), value, intent(in) :: odds !! strictly positive Type-I odds ratio
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_nchypergeom_fisher_ppf_f64
        function scifort_nchypergeom_wallenius_pmf_f64(k, m, n, draws, odds, loc) result(y) &
            bind(c,name="scifort_nchypergeom_wallenius_pmf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: m !! positive integer population size
            real(c_double), value, intent(in) :: n !! integer number of Type-I objects
            real(c_double), value, intent(in) :: draws !! integer sample size
            real(c_double), value, intent(in) :: odds !! strictly positive Type-I odds ratio
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_nchypergeom_wallenius_pmf_f64
        function scifort_nchypergeom_wallenius_cdf_f64(k, m, n, draws, odds, loc) result(y) &
            bind(c,name="scifort_nchypergeom_wallenius_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: k !! count or tail threshold; native lattice rules apply
            real(c_double), value, intent(in) :: m !! positive integer population size
            real(c_double), value, intent(in) :: n !! integer number of Type-I objects
            real(c_double), value, intent(in) :: draws !! integer sample size
            real(c_double), value, intent(in) :: odds !! strictly positive Type-I odds ratio
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_nchypergeom_wallenius_cdf_f64
        function scifort_nchypergeom_wallenius_ppf_f64(q, m, n, draws, odds, loc) result(y) &
            bind(c,name="scifort_nchypergeom_wallenius_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: m !! positive integer population size
            real(c_double), value, intent(in) :: n !! integer number of Type-I objects
            real(c_double), value, intent(in) :: draws !! integer sample size
            real(c_double), value, intent(in) :: odds !! strictly positive Type-I odds ratio
            real(c_double), value, intent(in) :: loc !! support shift required at this boundary
            real(c_double) :: y
        end function scifort_nchypergeom_wallenius_ppf_f64
    end interface

    real(dp), target :: x(8), actual(8), params(8,5)
    real(dp) :: expected(8), scalar, nan, posinf, neginf
    integer(c_int) :: status
    integer :: i, cases = 0
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    posinf = ieee_value(0.0_dp, ieee_positive_inf)
    neginf = ieee_value(0.0_dp, ieee_negative_inf)

    ! bernoulli_pmf
    x = [0.0_dp, 1.0_dp, 1.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = bernoulli_pmf(x(i), params(i,1), params(i,2))
        scalar = scifort_bernoulli_pmf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('bernoulli_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_bernoulli_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('bernoulli_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = bernoulli_pmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_bernoulli_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('bernoulli_pmf elementwise')
    ! bernoulli_logpmf
    x = [0.0_dp, 1.0_dp, 1.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = bernoulli_logpmf(x(i), params(i,1), params(i,2))
        scalar = scifort_bernoulli_logpmf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('bernoulli_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_bernoulli_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('bernoulli_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = bernoulli_logpmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_bernoulli_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('bernoulli_logpmf elementwise')
    ! bernoulli_cdf
    x = [0.0_dp, 1.0_dp, 1.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = bernoulli_cdf(x(i), params(i,1), params(i,2))
        scalar = scifort_bernoulli_cdf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('bernoulli_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_bernoulli_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('bernoulli_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = bernoulli_cdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_bernoulli_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('bernoulli_cdf elementwise')
    ! bernoulli_sf
    x = [0.0_dp, 1.0_dp, 1.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = bernoulli_sf(x(i), params(i,1), params(i,2))
        scalar = scifort_bernoulli_sf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('bernoulli_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_bernoulli_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('bernoulli_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = bernoulli_sf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_bernoulli_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('bernoulli_sf elementwise')
    ! bernoulli_logcdf
    x = [0.0_dp, 1.0_dp, 1.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = bernoulli_logcdf(x(i), params(i,1), params(i,2))
        scalar = scifort_bernoulli_logcdf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('bernoulli_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_bernoulli_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('bernoulli_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = bernoulli_logcdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_bernoulli_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('bernoulli_logcdf elementwise')
    ! bernoulli_logsf
    x = [0.0_dp, 1.0_dp, 1.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = bernoulli_logsf(x(i), params(i,1), params(i,2))
        scalar = scifort_bernoulli_logsf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('bernoulli_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_bernoulli_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('bernoulli_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = bernoulli_logsf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_bernoulli_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('bernoulli_logsf elementwise')
    ! bernoulli_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = bernoulli_ppf(x(i), params(i,1), params(i,2))
        scalar = scifort_bernoulli_ppf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('bernoulli_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_bernoulli_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('bernoulli_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = bernoulli_ppf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_bernoulli_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('bernoulli_ppf elementwise')
    ! bernoulli_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = bernoulli_isf(x(i), params(i,1), params(i,2))
        scalar = scifort_bernoulli_isf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('bernoulli_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_bernoulli_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('bernoulli_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = bernoulli_isf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_bernoulli_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('bernoulli_isf elementwise')
    ! poisson_pmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = poisson_pmf(x(i), params(i,1), params(i,2))
        scalar = scifort_poisson_pmf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('poisson_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_poisson_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('poisson_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = poisson_pmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_poisson_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('poisson_pmf elementwise')
    ! poisson_logpmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = poisson_logpmf(x(i), params(i,1), params(i,2))
        scalar = scifort_poisson_logpmf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('poisson_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_poisson_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('poisson_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = poisson_logpmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_poisson_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('poisson_logpmf elementwise')
    ! poisson_cdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = poisson_cdf(x(i), params(i,1), params(i,2))
        scalar = scifort_poisson_cdf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('poisson_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_poisson_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('poisson_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = poisson_cdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_poisson_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('poisson_cdf elementwise')
    ! poisson_sf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = poisson_sf(x(i), params(i,1), params(i,2))
        scalar = scifort_poisson_sf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('poisson_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_poisson_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('poisson_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = poisson_sf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_poisson_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('poisson_sf elementwise')
    ! poisson_logcdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = poisson_logcdf(x(i), params(i,1), params(i,2))
        scalar = scifort_poisson_logcdf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('poisson_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_poisson_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('poisson_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = poisson_logcdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_poisson_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('poisson_logcdf elementwise')
    ! poisson_logsf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = poisson_logsf(x(i), params(i,1), params(i,2))
        scalar = scifort_poisson_logsf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('poisson_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_poisson_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('poisson_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = poisson_logsf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_poisson_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('poisson_logsf elementwise')
    ! poisson_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = poisson_ppf(x(i), params(i,1), params(i,2))
        scalar = scifort_poisson_ppf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('poisson_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_poisson_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('poisson_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = poisson_ppf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_poisson_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('poisson_ppf elementwise')
    ! poisson_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = poisson_isf(x(i), params(i,1), params(i,2))
        scalar = scifort_poisson_isf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('poisson_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_poisson_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('poisson_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = poisson_isf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_poisson_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('poisson_isf elementwise')
    ! geometric_pmf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = geometric_pmf(x(i), params(i,1), params(i,2))
        scalar = scifort_geometric_pmf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('geometric_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_geometric_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('geometric_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = geometric_pmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_geometric_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('geometric_pmf elementwise')
    ! geometric_logpmf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = geometric_logpmf(x(i), params(i,1), params(i,2))
        scalar = scifort_geometric_logpmf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('geometric_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_geometric_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('geometric_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = geometric_logpmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_geometric_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('geometric_logpmf elementwise')
    ! geometric_cdf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = geometric_cdf(x(i), params(i,1), params(i,2))
        scalar = scifort_geometric_cdf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('geometric_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_geometric_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('geometric_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = geometric_cdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_geometric_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('geometric_cdf elementwise')
    ! geometric_sf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = geometric_sf(x(i), params(i,1), params(i,2))
        scalar = scifort_geometric_sf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('geometric_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_geometric_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('geometric_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = geometric_sf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_geometric_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('geometric_sf elementwise')
    ! geometric_logcdf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = geometric_logcdf(x(i), params(i,1), params(i,2))
        scalar = scifort_geometric_logcdf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('geometric_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_geometric_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('geometric_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = geometric_logcdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_geometric_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('geometric_logcdf elementwise')
    ! geometric_logsf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = geometric_logsf(x(i), params(i,1), params(i,2))
        scalar = scifort_geometric_logsf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('geometric_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_geometric_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('geometric_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = geometric_logsf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_geometric_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('geometric_logsf elementwise')
    ! geometric_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = geometric_ppf(x(i), params(i,1), params(i,2))
        scalar = scifort_geometric_ppf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('geometric_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_geometric_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('geometric_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = geometric_ppf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_geometric_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('geometric_ppf elementwise')
    ! geometric_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = geometric_isf(x(i), params(i,1), params(i,2))
        scalar = scifort_geometric_isf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('geometric_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_geometric_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('geometric_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = geometric_isf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_geometric_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('geometric_isf elementwise')
    ! binomial_pmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 5.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = binomial_pmf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_binomial_pmf_f64(x(i), 5.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('binomial_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_binomial_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('binomial_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = binomial_pmf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_binomial_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('binomial_pmf elementwise')
    ! binomial_logpmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 5.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = binomial_logpmf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_binomial_logpmf_f64(x(i), 5.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('binomial_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_binomial_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('binomial_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = binomial_logpmf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_binomial_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('binomial_logpmf elementwise')
    ! binomial_cdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 5.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = binomial_cdf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_binomial_cdf_f64(x(i), 5.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('binomial_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_binomial_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('binomial_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = binomial_cdf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_binomial_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('binomial_cdf elementwise')
    ! binomial_sf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 5.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = binomial_sf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_binomial_sf_f64(x(i), 5.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('binomial_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_binomial_sf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('binomial_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = binomial_sf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_binomial_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('binomial_sf elementwise')
    ! binomial_logcdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 5.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = binomial_logcdf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_binomial_logcdf_f64(x(i), 5.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('binomial_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_binomial_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('binomial_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = binomial_logcdf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_binomial_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('binomial_logcdf elementwise')
    ! binomial_logsf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 5.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = binomial_logsf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_binomial_logsf_f64(x(i), 5.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('binomial_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_binomial_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('binomial_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = binomial_logsf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_binomial_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('binomial_logsf elementwise')
    ! binomial_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 5.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = binomial_ppf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_binomial_ppf_f64(x(i), 5.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('binomial_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_binomial_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('binomial_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = binomial_ppf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_binomial_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('binomial_ppf elementwise')
    ! binomial_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 5.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = binomial_isf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_binomial_isf_f64(x(i), 5.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('binomial_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_binomial_isf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('binomial_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = binomial_isf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_binomial_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('binomial_isf elementwise')
    ! negative_binomial_pmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 3.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = negative_binomial_pmf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_negative_binomial_pmf_f64(x(i), 3.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('negative_binomial_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('negative_binomial_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = negative_binomial_pmf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('negative_binomial_pmf elementwise')
    ! negative_binomial_logpmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 3.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = negative_binomial_logpmf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_negative_binomial_logpmf_f64(x(i), 3.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('negative_binomial_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('negative_binomial_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = negative_binomial_logpmf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('negative_binomial_logpmf elementwise')
    ! negative_binomial_cdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 3.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = negative_binomial_cdf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_negative_binomial_cdf_f64(x(i), 3.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('negative_binomial_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('negative_binomial_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = negative_binomial_cdf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('negative_binomial_cdf elementwise')
    ! negative_binomial_sf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 3.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = negative_binomial_sf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_negative_binomial_sf_f64(x(i), 3.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('negative_binomial_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_sf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('negative_binomial_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = negative_binomial_sf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('negative_binomial_sf elementwise')
    ! negative_binomial_logcdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 3.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = negative_binomial_logcdf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_negative_binomial_logcdf_f64(x(i), 3.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('negative_binomial_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('negative_binomial_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = negative_binomial_logcdf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('negative_binomial_logcdf elementwise')
    ! negative_binomial_logsf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 3.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = negative_binomial_logsf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_negative_binomial_logsf_f64(x(i), 3.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('negative_binomial_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('negative_binomial_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = negative_binomial_logsf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('negative_binomial_logsf elementwise')
    ! negative_binomial_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 3.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = negative_binomial_ppf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_negative_binomial_ppf_f64(x(i), 3.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('negative_binomial_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('negative_binomial_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = negative_binomial_ppf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('negative_binomial_ppf elementwise')
    ! negative_binomial_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 3.0_dp
    params(:,2) = 0.4_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = negative_binomial_isf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_negative_binomial_isf_f64(x(i), 3.0_dp, 0.4_dp, 0.0_dp)
        call compare_one('negative_binomial_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_isf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('negative_binomial_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = negative_binomial_isf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_negative_binomial_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('negative_binomial_isf elementwise')
    ! randint_pmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = randint_pmf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_randint_pmf_f64(x(i), 0.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('randint_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_randint_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('randint_pmf uniform')
    params(2,2) = 0.0_dp
    do i=1,8
        expected(i) = randint_pmf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_randint_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('randint_pmf elementwise')
    ! randint_logpmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = randint_logpmf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_randint_logpmf_f64(x(i), 0.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('randint_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_randint_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('randint_logpmf uniform')
    params(2,2) = 0.0_dp
    do i=1,8
        expected(i) = randint_logpmf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_randint_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('randint_logpmf elementwise')
    ! randint_cdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = randint_cdf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_randint_cdf_f64(x(i), 0.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('randint_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_randint_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('randint_cdf uniform')
    params(2,2) = 0.0_dp
    do i=1,8
        expected(i) = randint_cdf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_randint_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('randint_cdf elementwise')
    ! randint_sf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = randint_sf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_randint_sf_f64(x(i), 0.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('randint_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_randint_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('randint_sf uniform')
    params(2,2) = 0.0_dp
    do i=1,8
        expected(i) = randint_sf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_randint_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('randint_sf elementwise')
    ! randint_logcdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = randint_logcdf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_randint_logcdf_f64(x(i), 0.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('randint_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_randint_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('randint_logcdf uniform')
    params(2,2) = 0.0_dp
    do i=1,8
        expected(i) = randint_logcdf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_randint_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('randint_logcdf elementwise')
    ! randint_logsf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = randint_logsf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_randint_logsf_f64(x(i), 0.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('randint_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_randint_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('randint_logsf uniform')
    params(2,2) = 0.0_dp
    do i=1,8
        expected(i) = randint_logsf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_randint_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('randint_logsf elementwise')
    ! randint_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = randint_ppf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_randint_ppf_f64(x(i), 0.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('randint_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_randint_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('randint_ppf uniform')
    params(2,2) = 0.0_dp
    do i=1,8
        expected(i) = randint_ppf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_randint_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('randint_ppf elementwise')
    ! randint_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = randint_isf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_randint_isf_f64(x(i), 0.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('randint_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_randint_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('randint_isf uniform')
    params(2,2) = 0.0_dp
    do i=1,8
        expected(i) = randint_isf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_randint_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('randint_isf elementwise')
    ! planck_pmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = planck_pmf(x(i), params(i,1), params(i,2))
        scalar = scifort_planck_pmf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('planck_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_planck_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('planck_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = planck_pmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_planck_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('planck_pmf elementwise')
    ! planck_logpmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = planck_logpmf(x(i), params(i,1), params(i,2))
        scalar = scifort_planck_logpmf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('planck_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_planck_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('planck_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = planck_logpmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_planck_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('planck_logpmf elementwise')
    ! planck_cdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = planck_cdf(x(i), params(i,1), params(i,2))
        scalar = scifort_planck_cdf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('planck_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_planck_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('planck_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = planck_cdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_planck_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('planck_cdf elementwise')
    ! planck_sf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = planck_sf(x(i), params(i,1), params(i,2))
        scalar = scifort_planck_sf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('planck_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_planck_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('planck_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = planck_sf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_planck_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('planck_sf elementwise')
    ! planck_logcdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = planck_logcdf(x(i), params(i,1), params(i,2))
        scalar = scifort_planck_logcdf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('planck_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_planck_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('planck_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = planck_logcdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_planck_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('planck_logcdf elementwise')
    ! planck_logsf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = planck_logsf(x(i), params(i,1), params(i,2))
        scalar = scifort_planck_logsf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('planck_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_planck_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('planck_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = planck_logsf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_planck_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('planck_logsf elementwise')
    ! planck_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = planck_ppf(x(i), params(i,1), params(i,2))
        scalar = scifort_planck_ppf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('planck_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_planck_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('planck_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = planck_ppf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_planck_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('planck_ppf elementwise')
    ! planck_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = planck_isf(x(i), params(i,1), params(i,2))
        scalar = scifort_planck_isf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('planck_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_planck_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('planck_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = planck_isf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_planck_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('planck_isf elementwise')
    ! dlaplace_pmf
    x = [-1.0_dp, 0.0_dp, 2.0_dp, 0.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = dlaplace_pmf(x(i), params(i,1), params(i,2))
        scalar = scifort_dlaplace_pmf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('dlaplace_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_dlaplace_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('dlaplace_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = dlaplace_pmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_dlaplace_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('dlaplace_pmf elementwise')
    ! dlaplace_logpmf
    x = [-1.0_dp, 0.0_dp, 2.0_dp, 0.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = dlaplace_logpmf(x(i), params(i,1), params(i,2))
        scalar = scifort_dlaplace_logpmf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('dlaplace_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_dlaplace_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('dlaplace_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = dlaplace_logpmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_dlaplace_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('dlaplace_logpmf elementwise')
    ! dlaplace_cdf
    x = [-1.0_dp, 0.0_dp, 2.0_dp, 0.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = dlaplace_cdf(x(i), params(i,1), params(i,2))
        scalar = scifort_dlaplace_cdf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('dlaplace_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_dlaplace_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('dlaplace_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = dlaplace_cdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_dlaplace_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('dlaplace_cdf elementwise')
    ! dlaplace_sf
    x = [-1.0_dp, 0.0_dp, 2.0_dp, 0.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = dlaplace_sf(x(i), params(i,1), params(i,2))
        scalar = scifort_dlaplace_sf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('dlaplace_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_dlaplace_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('dlaplace_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = dlaplace_sf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_dlaplace_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('dlaplace_sf elementwise')
    ! dlaplace_logcdf
    x = [-1.0_dp, 0.0_dp, 2.0_dp, 0.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = dlaplace_logcdf(x(i), params(i,1), params(i,2))
        scalar = scifort_dlaplace_logcdf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('dlaplace_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_dlaplace_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('dlaplace_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = dlaplace_logcdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_dlaplace_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('dlaplace_logcdf elementwise')
    ! dlaplace_logsf
    x = [-1.0_dp, 0.0_dp, 2.0_dp, 0.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = dlaplace_logsf(x(i), params(i,1), params(i,2))
        scalar = scifort_dlaplace_logsf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('dlaplace_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_dlaplace_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('dlaplace_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = dlaplace_logsf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_dlaplace_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('dlaplace_logsf elementwise')
    ! dlaplace_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = dlaplace_ppf(x(i), params(i,1), params(i,2))
        scalar = scifort_dlaplace_ppf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('dlaplace_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_dlaplace_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('dlaplace_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = dlaplace_ppf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_dlaplace_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('dlaplace_ppf elementwise')
    ! dlaplace_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.7_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = dlaplace_isf(x(i), params(i,1), params(i,2))
        scalar = scifort_dlaplace_isf_f64(x(i), 0.7_dp, 0.0_dp)
        call compare_one('dlaplace_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_dlaplace_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 0.0_dp, c_loc(actual), status)
    call compare('dlaplace_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = dlaplace_isf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_dlaplace_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('dlaplace_isf elementwise')
    ! logser_pmf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = logser_pmf(x(i), params(i,1), params(i,2))
        scalar = scifort_logser_pmf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('logser_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_logser_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('logser_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = logser_pmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_logser_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('logser_pmf elementwise')
    ! logser_logpmf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = logser_logpmf(x(i), params(i,1), params(i,2))
        scalar = scifort_logser_logpmf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('logser_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_logser_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('logser_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = logser_logpmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_logser_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('logser_logpmf elementwise')
    ! logser_cdf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = logser_cdf(x(i), params(i,1), params(i,2))
        scalar = scifort_logser_cdf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('logser_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_logser_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('logser_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = logser_cdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_logser_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('logser_cdf elementwise')
    ! logser_sf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = logser_sf(x(i), params(i,1), params(i,2))
        scalar = scifort_logser_sf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('logser_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_logser_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('logser_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = logser_sf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_logser_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('logser_sf elementwise')
    ! logser_logcdf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = logser_logcdf(x(i), params(i,1), params(i,2))
        scalar = scifort_logser_logcdf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('logser_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_logser_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('logser_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = logser_logcdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_logser_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('logser_logcdf elementwise')
    ! logser_logsf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = logser_logsf(x(i), params(i,1), params(i,2))
        scalar = scifort_logser_logsf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('logser_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_logser_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('logser_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = logser_logsf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_logser_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('logser_logsf elementwise')
    ! logser_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = logser_ppf(x(i), params(i,1), params(i,2))
        scalar = scifort_logser_ppf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('logser_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_logser_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('logser_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = logser_ppf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_logser_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('logser_ppf elementwise')
    ! logser_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.4_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = logser_isf(x(i), params(i,1), params(i,2))
        scalar = scifort_logser_isf_f64(x(i), 0.4_dp, 0.0_dp)
        call compare_one('logser_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_logser_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.0_dp, c_loc(actual), status)
    call compare('logser_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = logser_isf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_logser_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('logser_isf elementwise')
    ! betabinom_pmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 5.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betabinom_pmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betabinom_pmf_f64(x(i), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('betabinom_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betabinom_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betabinom_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betabinom_pmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betabinom_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betabinom_pmf elementwise')
    ! betabinom_logpmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 5.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betabinom_logpmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betabinom_logpmf_f64(x(i), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('betabinom_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betabinom_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betabinom_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betabinom_logpmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betabinom_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betabinom_logpmf elementwise')
    ! betabinom_cdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 5.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betabinom_cdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betabinom_cdf_f64(x(i), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('betabinom_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betabinom_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betabinom_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betabinom_cdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betabinom_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betabinom_cdf elementwise')
    ! betabinom_sf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 5.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betabinom_sf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betabinom_sf_f64(x(i), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('betabinom_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betabinom_sf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betabinom_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betabinom_sf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betabinom_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betabinom_sf elementwise')
    ! betabinom_logcdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 5.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betabinom_logcdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betabinom_logcdf_f64(x(i), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('betabinom_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betabinom_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betabinom_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betabinom_logcdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betabinom_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betabinom_logcdf elementwise')
    ! betabinom_logsf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 5.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betabinom_logsf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betabinom_logsf_f64(x(i), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('betabinom_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betabinom_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betabinom_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betabinom_logsf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betabinom_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betabinom_logsf elementwise')
    ! betabinom_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 5.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betabinom_ppf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betabinom_ppf_f64(x(i), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('betabinom_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betabinom_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betabinom_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betabinom_ppf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betabinom_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betabinom_ppf elementwise')
    ! betabinom_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 5.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betabinom_isf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betabinom_isf_f64(x(i), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('betabinom_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betabinom_isf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betabinom_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betabinom_isf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betabinom_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betabinom_isf elementwise')
    ! hypergeom_pmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = hypergeom_pmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_hypergeom_pmf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('hypergeom_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_hypergeom_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('hypergeom_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = hypergeom_pmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_hypergeom_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('hypergeom_pmf elementwise')
    ! hypergeom_logpmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = hypergeom_logpmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_hypergeom_logpmf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('hypergeom_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_hypergeom_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('hypergeom_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = hypergeom_logpmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_hypergeom_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('hypergeom_logpmf elementwise')
    ! hypergeom_cdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = hypergeom_cdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_hypergeom_cdf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('hypergeom_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_hypergeom_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('hypergeom_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = hypergeom_cdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_hypergeom_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('hypergeom_cdf elementwise')
    ! hypergeom_sf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = hypergeom_sf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_hypergeom_sf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('hypergeom_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_hypergeom_sf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('hypergeom_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = hypergeom_sf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_hypergeom_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('hypergeom_sf elementwise')
    ! hypergeom_logcdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = hypergeom_logcdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_hypergeom_logcdf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('hypergeom_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_hypergeom_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('hypergeom_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = hypergeom_logcdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_hypergeom_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('hypergeom_logcdf elementwise')
    ! hypergeom_logsf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = hypergeom_logsf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_hypergeom_logsf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('hypergeom_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_hypergeom_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('hypergeom_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = hypergeom_logsf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_hypergeom_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('hypergeom_logsf elementwise')
    ! hypergeom_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = hypergeom_ppf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_hypergeom_ppf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('hypergeom_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_hypergeom_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('hypergeom_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = hypergeom_ppf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_hypergeom_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('hypergeom_ppf elementwise')
    ! hypergeom_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = hypergeom_isf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_hypergeom_isf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('hypergeom_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_hypergeom_isf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('hypergeom_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = hypergeom_isf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_hypergeom_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('hypergeom_isf elementwise')
    ! nhypergeom_pmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = nhypergeom_pmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_nhypergeom_pmf_f64(x(i), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('nhypergeom_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('nhypergeom_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nhypergeom_pmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('nhypergeom_pmf elementwise')
    ! nhypergeom_logpmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = nhypergeom_logpmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_nhypergeom_logpmf_f64(x(i), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('nhypergeom_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('nhypergeom_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nhypergeom_logpmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('nhypergeom_logpmf elementwise')
    ! nhypergeom_cdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = nhypergeom_cdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_nhypergeom_cdf_f64(x(i), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('nhypergeom_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('nhypergeom_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nhypergeom_cdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('nhypergeom_cdf elementwise')
    ! nhypergeom_sf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = nhypergeom_sf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_nhypergeom_sf_f64(x(i), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('nhypergeom_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_sf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('nhypergeom_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nhypergeom_sf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('nhypergeom_sf elementwise')
    ! nhypergeom_logcdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = nhypergeom_logcdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_nhypergeom_logcdf_f64(x(i), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('nhypergeom_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('nhypergeom_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nhypergeom_logcdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('nhypergeom_logcdf elementwise')
    ! nhypergeom_logsf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = nhypergeom_logsf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_nhypergeom_logsf_f64(x(i), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('nhypergeom_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('nhypergeom_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nhypergeom_logsf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('nhypergeom_logsf elementwise')
    ! nhypergeom_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = nhypergeom_ppf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_nhypergeom_ppf_f64(x(i), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('nhypergeom_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('nhypergeom_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nhypergeom_ppf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('nhypergeom_ppf elementwise')
    ! nhypergeom_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 3.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = nhypergeom_isf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_nhypergeom_isf_f64(x(i), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('nhypergeom_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_isf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('nhypergeom_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nhypergeom_isf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_nhypergeom_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('nhypergeom_isf elementwise')
    ! boltzmann_pmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = boltzmann_pmf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_boltzmann_pmf_f64(x(i), 0.7_dp, 5.0_dp, 0.0_dp)
        call compare_one('boltzmann_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_boltzmann_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('boltzmann_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = boltzmann_pmf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_boltzmann_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('boltzmann_pmf elementwise')
    ! boltzmann_logpmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = boltzmann_logpmf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_boltzmann_logpmf_f64(x(i), 0.7_dp, 5.0_dp, 0.0_dp)
        call compare_one('boltzmann_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_boltzmann_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('boltzmann_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = boltzmann_logpmf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_boltzmann_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('boltzmann_logpmf elementwise')
    ! boltzmann_cdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = boltzmann_cdf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_boltzmann_cdf_f64(x(i), 0.7_dp, 5.0_dp, 0.0_dp)
        call compare_one('boltzmann_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_boltzmann_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('boltzmann_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = boltzmann_cdf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_boltzmann_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('boltzmann_cdf elementwise')
    ! boltzmann_sf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = boltzmann_sf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_boltzmann_sf_f64(x(i), 0.7_dp, 5.0_dp, 0.0_dp)
        call compare_one('boltzmann_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_boltzmann_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('boltzmann_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = boltzmann_sf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_boltzmann_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('boltzmann_sf elementwise')
    ! boltzmann_logcdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = boltzmann_logcdf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_boltzmann_logcdf_f64(x(i), 0.7_dp, 5.0_dp, 0.0_dp)
        call compare_one('boltzmann_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_boltzmann_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('boltzmann_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = boltzmann_logcdf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_boltzmann_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('boltzmann_logcdf elementwise')
    ! boltzmann_logsf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 0.7_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = boltzmann_logsf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_boltzmann_logsf_f64(x(i), 0.7_dp, 5.0_dp, 0.0_dp)
        call compare_one('boltzmann_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_boltzmann_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('boltzmann_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = boltzmann_logsf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_boltzmann_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('boltzmann_logsf elementwise')
    ! boltzmann_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.7_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = boltzmann_ppf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_boltzmann_ppf_f64(x(i), 0.7_dp, 5.0_dp, 0.0_dp)
        call compare_one('boltzmann_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_boltzmann_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('boltzmann_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = boltzmann_ppf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_boltzmann_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('boltzmann_ppf elementwise')
    ! boltzmann_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 0.7_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = boltzmann_isf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_boltzmann_isf_f64(x(i), 0.7_dp, 5.0_dp, 0.0_dp)
        call compare_one('boltzmann_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_boltzmann_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.7_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('boltzmann_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = boltzmann_isf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_boltzmann_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('boltzmann_isf elementwise')
    ! betanbinom_pmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 3.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betanbinom_pmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betanbinom_pmf_f64(x(i), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('betanbinom_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betanbinom_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betanbinom_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betanbinom_pmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betanbinom_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betanbinom_pmf elementwise')
    ! betanbinom_logpmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 3.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betanbinom_logpmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betanbinom_logpmf_f64(x(i), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('betanbinom_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betanbinom_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betanbinom_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betanbinom_logpmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betanbinom_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betanbinom_logpmf elementwise')
    ! betanbinom_cdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 3.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betanbinom_cdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betanbinom_cdf_f64(x(i), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('betanbinom_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betanbinom_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betanbinom_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betanbinom_cdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betanbinom_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betanbinom_cdf elementwise')
    ! betanbinom_sf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 3.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betanbinom_sf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betanbinom_sf_f64(x(i), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('betanbinom_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betanbinom_sf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betanbinom_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betanbinom_sf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betanbinom_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betanbinom_sf elementwise')
    ! betanbinom_logcdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 3.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betanbinom_logcdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betanbinom_logcdf_f64(x(i), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('betanbinom_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betanbinom_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betanbinom_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betanbinom_logcdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betanbinom_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betanbinom_logcdf elementwise')
    ! betanbinom_logsf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 3.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betanbinom_logsf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betanbinom_logsf_f64(x(i), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('betanbinom_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betanbinom_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betanbinom_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betanbinom_logsf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betanbinom_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betanbinom_logsf elementwise')
    ! betanbinom_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 3.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betanbinom_ppf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betanbinom_ppf_f64(x(i), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('betanbinom_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betanbinom_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betanbinom_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betanbinom_ppf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betanbinom_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betanbinom_ppf elementwise')
    ! betanbinom_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 3.0_dp
    params(:,2) = 2.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 0.0_dp
    do i=1,8
        expected(i) = betanbinom_isf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
        scalar = scifort_betanbinom_isf_f64(x(i), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp)
        call compare_one('betanbinom_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_betanbinom_isf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('betanbinom_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = betanbinom_isf(x(i), params(i,1), params(i,2), params(i,3), params(i,4))
    end do
    actual = 77.0_dp
    call scifort_betanbinom_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), actual, status)
    call compare('betanbinom_isf elementwise')
    ! yulesimon_pmf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = yulesimon_pmf(x(i), params(i,1), params(i,2))
        scalar = scifort_yulesimon_pmf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('yulesimon_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_yulesimon_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('yulesimon_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = yulesimon_pmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_yulesimon_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('yulesimon_pmf elementwise')
    ! yulesimon_logpmf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = yulesimon_logpmf(x(i), params(i,1), params(i,2))
        scalar = scifort_yulesimon_logpmf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('yulesimon_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_yulesimon_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('yulesimon_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = yulesimon_logpmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_yulesimon_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('yulesimon_logpmf elementwise')
    ! yulesimon_cdf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = yulesimon_cdf(x(i), params(i,1), params(i,2))
        scalar = scifort_yulesimon_cdf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('yulesimon_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_yulesimon_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('yulesimon_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = yulesimon_cdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_yulesimon_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('yulesimon_cdf elementwise')
    ! yulesimon_sf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = yulesimon_sf(x(i), params(i,1), params(i,2))
        scalar = scifort_yulesimon_sf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('yulesimon_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_yulesimon_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('yulesimon_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = yulesimon_sf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_yulesimon_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('yulesimon_sf elementwise')
    ! yulesimon_logcdf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = yulesimon_logcdf(x(i), params(i,1), params(i,2))
        scalar = scifort_yulesimon_logcdf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('yulesimon_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_yulesimon_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('yulesimon_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = yulesimon_logcdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_yulesimon_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('yulesimon_logcdf elementwise')
    ! yulesimon_logsf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = yulesimon_logsf(x(i), params(i,1), params(i,2))
        scalar = scifort_yulesimon_logsf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('yulesimon_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_yulesimon_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('yulesimon_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = yulesimon_logsf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_yulesimon_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('yulesimon_logsf elementwise')
    ! yulesimon_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = yulesimon_ppf(x(i), params(i,1), params(i,2))
        scalar = scifort_yulesimon_ppf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('yulesimon_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_yulesimon_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('yulesimon_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = yulesimon_ppf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_yulesimon_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('yulesimon_ppf elementwise')
    ! yulesimon_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = yulesimon_isf(x(i), params(i,1), params(i,2))
        scalar = scifort_yulesimon_isf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('yulesimon_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_yulesimon_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('yulesimon_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = yulesimon_isf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_yulesimon_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('yulesimon_isf elementwise')
    ! zipf_pmf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = zipf_pmf(x(i), params(i,1), params(i,2))
        scalar = scifort_zipf_pmf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('zipf_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipf_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipf_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipf_pmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_zipf_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('zipf_pmf elementwise')
    ! zipf_logpmf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = zipf_logpmf(x(i), params(i,1), params(i,2))
        scalar = scifort_zipf_logpmf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('zipf_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipf_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipf_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipf_logpmf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_zipf_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('zipf_logpmf elementwise')
    ! zipf_cdf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = zipf_cdf(x(i), params(i,1), params(i,2))
        scalar = scifort_zipf_cdf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('zipf_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipf_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipf_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipf_cdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_zipf_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('zipf_cdf elementwise')
    ! zipf_sf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = zipf_sf(x(i), params(i,1), params(i,2))
        scalar = scifort_zipf_sf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('zipf_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipf_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipf_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipf_sf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_zipf_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('zipf_sf elementwise')
    ! zipf_logcdf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = zipf_logcdf(x(i), params(i,1), params(i,2))
        scalar = scifort_zipf_logcdf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('zipf_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipf_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipf_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipf_logcdf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_zipf_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('zipf_logcdf elementwise')
    ! zipf_logsf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = zipf_logsf(x(i), params(i,1), params(i,2))
        scalar = scifort_zipf_logsf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('zipf_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipf_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipf_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipf_logsf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_zipf_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('zipf_logsf elementwise')
    ! zipf_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = zipf_ppf(x(i), params(i,1), params(i,2))
        scalar = scifort_zipf_ppf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('zipf_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipf_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipf_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipf_ppf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_zipf_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('zipf_ppf elementwise')
    ! zipf_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 2.0_dp
    params(:,2) = 0.0_dp
    do i=1,8
        expected(i) = zipf_isf(x(i), params(i,1), params(i,2))
        scalar = scifort_zipf_isf_f64(x(i), 2.0_dp, 0.0_dp)
        call compare_one('zipf_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipf_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipf_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipf_isf(x(i), params(i,1), params(i,2))
    end do
    actual = 77.0_dp
    call scifort_zipf_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), actual, status)
    call compare('zipf_isf elementwise')
    ! zipfian_pmf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = zipfian_pmf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_zipfian_pmf_f64(x(i), 2.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('zipfian_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipfian_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipfian_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipfian_pmf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_zipfian_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('zipfian_pmf elementwise')
    ! zipfian_logpmf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = zipfian_logpmf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_zipfian_logpmf_f64(x(i), 2.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('zipfian_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipfian_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipfian_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipfian_logpmf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_zipfian_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('zipfian_logpmf elementwise')
    ! zipfian_cdf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = zipfian_cdf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_zipfian_cdf_f64(x(i), 2.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('zipfian_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipfian_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipfian_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipfian_cdf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_zipfian_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('zipfian_cdf elementwise')
    ! zipfian_sf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = zipfian_sf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_zipfian_sf_f64(x(i), 2.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('zipfian_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipfian_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipfian_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipfian_sf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_zipfian_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('zipfian_sf elementwise')
    ! zipfian_logcdf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = zipfian_logcdf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_zipfian_logcdf_f64(x(i), 2.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('zipfian_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipfian_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipfian_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipfian_logcdf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_zipfian_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('zipfian_logcdf elementwise')
    ! zipfian_logsf
    x = [1.0_dp, 2.0_dp, 3.0_dp, 2.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = zipfian_logsf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_zipfian_logsf_f64(x(i), 2.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('zipfian_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipfian_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipfian_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipfian_logsf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_zipfian_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('zipfian_logsf elementwise')
    ! zipfian_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 2.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = zipfian_ppf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_zipfian_ppf_f64(x(i), 2.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('zipfian_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipfian_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipfian_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipfian_ppf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_zipfian_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('zipfian_ppf elementwise')
    ! zipfian_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 2.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = zipfian_isf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_zipfian_isf_f64(x(i), 2.0_dp, 5.0_dp, 0.0_dp)
        call compare_one('zipfian_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_zipfian_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 5.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('zipfian_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = zipfian_isf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_zipfian_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('zipfian_isf elementwise')
    ! skellam_pmf
    x = [-1.0_dp, 0.0_dp, 2.0_dp, 0.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 3.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = skellam_pmf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_skellam_pmf_f64(x(i), 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('skellam_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_skellam_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('skellam_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = skellam_pmf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_skellam_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('skellam_pmf elementwise')
    ! skellam_logpmf
    x = [-1.0_dp, 0.0_dp, 2.0_dp, 0.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 3.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = skellam_logpmf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_skellam_logpmf_f64(x(i), 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('skellam_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_skellam_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('skellam_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = skellam_logpmf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_skellam_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('skellam_logpmf elementwise')
    ! skellam_cdf
    x = [-1.0_dp, 0.0_dp, 2.0_dp, 0.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 3.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = skellam_cdf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_skellam_cdf_f64(x(i), 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('skellam_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_skellam_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('skellam_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = skellam_cdf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_skellam_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('skellam_cdf elementwise')
    ! skellam_sf
    x = [-1.0_dp, 0.0_dp, 2.0_dp, 0.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 3.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = skellam_sf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_skellam_sf_f64(x(i), 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('skellam_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_skellam_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('skellam_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = skellam_sf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_skellam_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('skellam_sf elementwise')
    ! skellam_logcdf
    x = [-1.0_dp, 0.0_dp, 2.0_dp, 0.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 3.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = skellam_logcdf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_skellam_logcdf_f64(x(i), 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('skellam_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_skellam_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('skellam_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = skellam_logcdf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_skellam_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('skellam_logcdf elementwise')
    ! skellam_logsf
    x = [-1.0_dp, 0.0_dp, 2.0_dp, 0.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 2.0_dp
    params(:,2) = 3.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = skellam_logsf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_skellam_logsf_f64(x(i), 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('skellam_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_skellam_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('skellam_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = skellam_logsf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_skellam_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('skellam_logsf elementwise')
    ! skellam_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 2.0_dp
    params(:,2) = 3.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = skellam_ppf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_skellam_ppf_f64(x(i), 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('skellam_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_skellam_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('skellam_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = skellam_ppf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_skellam_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('skellam_ppf elementwise')
    ! skellam_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 2.0_dp
    params(:,2) = 3.0_dp
    params(:,3) = 0.0_dp
    do i=1,8
        expected(i) = skellam_isf(x(i), params(i,1), params(i,2), params(i,3))
        scalar = scifort_skellam_isf_f64(x(i), 2.0_dp, 3.0_dp, 0.0_dp)
        call compare_one('skellam_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_skellam_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 3.0_dp, 0.0_dp, c_loc(actual), status)
    call compare('skellam_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = skellam_isf(x(i), params(i,1), params(i,2), params(i,3))
    end do
    actual = 77.0_dp
    call scifort_skellam_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), actual, status)
    call compare('skellam_isf elementwise')
    ! nchypergeom_fisher_pmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_pmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_fisher_pmf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_fisher_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_fisher_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_pmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_fisher_pmf elementwise')
    ! nchypergeom_fisher_logpmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_logpmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_fisher_logpmf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_fisher_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_fisher_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_logpmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_fisher_logpmf elementwise')
    ! nchypergeom_fisher_cdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_cdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_fisher_cdf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_fisher_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_fisher_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_cdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_fisher_cdf elementwise')
    ! nchypergeom_fisher_sf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_sf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_fisher_sf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_fisher_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_sf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_fisher_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_sf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_fisher_sf elementwise')
    ! nchypergeom_fisher_logcdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_logcdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_fisher_logcdf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_fisher_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_fisher_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_logcdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_fisher_logcdf elementwise')
    ! nchypergeom_fisher_logsf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_logsf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_fisher_logsf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_fisher_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_fisher_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_logsf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_fisher_logsf elementwise')
    ! nchypergeom_fisher_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_ppf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_fisher_ppf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_fisher_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_fisher_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_ppf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_fisher_ppf elementwise')
    ! nchypergeom_fisher_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_isf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_fisher_isf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_fisher_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_isf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_fisher_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_fisher_isf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_fisher_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_fisher_isf elementwise')
    ! nchypergeom_wallenius_pmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_pmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_wallenius_pmf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_wallenius_pmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_pmf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_wallenius_pmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_pmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_pmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_wallenius_pmf elementwise')
    ! nchypergeom_wallenius_logpmf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_logpmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_wallenius_logpmf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_wallenius_logpmf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_logpmf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_wallenius_logpmf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_logpmf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_logpmf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_wallenius_logpmf elementwise')
    ! nchypergeom_wallenius_cdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_cdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_wallenius_cdf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_wallenius_cdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_wallenius_cdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_cdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_cdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_wallenius_cdf elementwise')
    ! nchypergeom_wallenius_sf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_sf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_wallenius_sf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_wallenius_sf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_sf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_wallenius_sf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_sf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_sf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_wallenius_sf elementwise')
    ! nchypergeom_wallenius_logcdf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_logcdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_wallenius_logcdf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_wallenius_logcdf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_wallenius_logcdf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_logcdf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_logcdf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_wallenius_logcdf elementwise')
    ! nchypergeom_wallenius_logsf
    x = [0.0_dp, 1.0_dp, 2.0_dp, 1.25_dp, neginf, posinf, nan, 40.0_dp]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_logsf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_wallenius_logsf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_wallenius_logsf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_wallenius_logsf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_logsf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_logsf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_wallenius_logsf elementwise')
    ! nchypergeom_wallenius_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_ppf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_wallenius_ppf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_wallenius_ppf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_wallenius_ppf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_ppf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_ppf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_wallenius_ppf elementwise')
    ! nchypergeom_wallenius_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    params(:,1) = 12.0_dp
    params(:,2) = 5.0_dp
    params(:,3) = 4.0_dp
    params(:,4) = 1.5_dp
    params(:,5) = 0.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_isf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
        scalar = scifort_nchypergeom_wallenius_isf_f64(x(i), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
        call compare_one('nchypergeom_wallenius_isf scalar', expected(i), scalar)
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_isf_vec_f64( &
        8_c_size_t, c_loc(x), 12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, c_loc(actual), status)
    call compare('nchypergeom_wallenius_isf uniform')
    params(2,1) = -1.0_dp
    do i=1,8
        expected(i) = nchypergeom_wallenius_isf(x(i), params(i,1), params(i,2), params(i,3), params(i,4), params(i,5))
    end do
    actual = 77.0_dp
    call scifort_nchypergeom_wallenius_isf_elementwise_f64( &
        8_c_size_t, x, params(:,1), params(:,2), params(:,3), params(:,4), params(:,5), actual, status)
    call compare('nchypergeom_wallenius_isf elementwise')
    print '(a,i0)', 'discrete probability native/C values: ', cases
contains
    subroutine compare(label)
        character(*), intent(in) :: label !! family, method and calling form
        integer :: j
        if (status /= 0) then
            print *, label, ': unexpected status', status
            stop 1
        end if
        do j=1,size(expected)
            call compare_one(label, expected(j), actual(j))
        end do
    end subroutine compare

    subroutine compare_one(label, wanted, got)
        character(*), intent(in) :: label !! family, method and calling form
        real(dp), intent(in) :: wanted !! native reference, including NaN and infinity
        real(dp), intent(in) :: got !! C result to compare to the native call
        if (ieee_is_nan(wanted) .and. ieee_is_nan(got)) then
            cases=cases+1
            return
        end if
        if (wanted /= got) then
            print *, label, ': result mismatch', wanted, got
            stop 2
        end if
        cases=cases+1
    end subroutine compare_one
end program test_discrete_probability_c_api
