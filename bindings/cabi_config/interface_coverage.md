# Reviewed interface coverage

Reviewed C batch and Python policy only; not a whole-project inventory.

| Interface | Count |
| --- | ---: |
| exports | 6879 |
| scalar | 1192 |
| bulk | 1192 |
| array_adapters | 5437 |
| elementwise | 1192 |
| python | 6629 |

| Module | Export | Scalar C | Bulk C | Array adapter | Elementwise C | Python |
| --- | --- | --- | --- | --- | --- | --- |
| scifort_adaptive_quadrature_bridge | adaptive_quad |  |  | scifort_quad_f64 |  | adaptive_quadrature.quad |
| scifort_adaptive_quadrature_bridge | adaptive_quad_vec |  |  | scifort_quad_vec_f64 |  | adaptive_quadrature.quad_vec |
| scifort_airy | ai_zeros |  |  | scifort_ai_zeros_f64 |  | airy_zeros.ai_zeros |
| scifort_airy | airy |  |  |  |  |  |
| scifort_airy | airy_status_invalid_argument |  |  |  |  |  |
| scifort_airy | airy_status_numerical_failure |  |  |  |  |  |
| scifort_airy | airy_status_success |  |  |  |  |  |
| scifort_airy | airye |  |  |  |  |  |
| scifort_airy | bi_zeros |  |  | scifort_bi_zeros_f64 |  | airy_zeros.bi_zeros |
| scifort_airy | itairy |  |  |  |  |  |
| scifort_airy_values_bridge | values_airye |  |  | scifort_airye_f64 |  | airy_values.airye |
| scifort_airy_values_bridge | values_airye_array |  |  | scifort_airye_array_f64 |  | airy_values.airye_array |
| scifort_airy_values_bridge | values_complex_airye_array |  |  | scifort_complex_airye_array_f64 |  | airy_values.complex_airye_array |
| scifort_airy_values_bridge | values_itairy |  |  | scifort_itairy_f64 |  | airy_values.itairy |
| scifort_airy_values_bridge | values_itairy_array |  |  | scifort_itairy_array_f64 |  | airy_values.itairy_array |
| scifort_alpha_probability_bridge | alpha_cdf | scifort_alpha_cdf_f64 | scifort_alpha_cdf_vec_f64 |  | scifort_alpha_cdf_elementwise_f64 | alpha.cdf |
| scifort_alpha_probability_bridge | alpha_isf | scifort_alpha_isf_f64 | scifort_alpha_isf_vec_f64 |  | scifort_alpha_isf_elementwise_f64 | alpha.isf |
| scifort_alpha_probability_bridge | alpha_logcdf | scifort_alpha_logcdf_f64 | scifort_alpha_logcdf_vec_f64 |  | scifort_alpha_logcdf_elementwise_f64 | alpha.logcdf |
| scifort_alpha_probability_bridge | alpha_logpdf | scifort_alpha_logpdf_f64 | scifort_alpha_logpdf_vec_f64 |  | scifort_alpha_logpdf_elementwise_f64 | alpha.logpdf |
| scifort_alpha_probability_bridge | alpha_logsf | scifort_alpha_logsf_f64 | scifort_alpha_logsf_vec_f64 |  | scifort_alpha_logsf_elementwise_f64 | alpha.logsf |
| scifort_alpha_probability_bridge | alpha_pdf | scifort_alpha_pdf_f64 | scifort_alpha_pdf_vec_f64 |  | scifort_alpha_pdf_elementwise_f64 | alpha.pdf |
| scifort_alpha_probability_bridge | alpha_ppf | scifort_alpha_ppf_f64 | scifort_alpha_ppf_vec_f64 |  | scifort_alpha_ppf_elementwise_f64 | alpha.ppf |
| scifort_alpha_probability_bridge | alpha_sf | scifort_alpha_sf_f64 | scifort_alpha_sf_vec_f64 |  | scifort_alpha_sf_elementwise_f64 | alpha.sf |
| scifort_anglit_probability_bridge | anglit_cdf | scifort_anglit_cdf_f64 | scifort_anglit_cdf_vec_f64 |  | scifort_anglit_cdf_elementwise_f64 | anglit.cdf |
| scifort_anglit_probability_bridge | anglit_isf | scifort_anglit_isf_f64 | scifort_anglit_isf_vec_f64 |  | scifort_anglit_isf_elementwise_f64 | anglit.isf |
| scifort_anglit_probability_bridge | anglit_logcdf | scifort_anglit_logcdf_f64 | scifort_anglit_logcdf_vec_f64 |  | scifort_anglit_logcdf_elementwise_f64 | anglit.logcdf |
| scifort_anglit_probability_bridge | anglit_logpdf | scifort_anglit_logpdf_f64 | scifort_anglit_logpdf_vec_f64 |  | scifort_anglit_logpdf_elementwise_f64 | anglit.logpdf |
| scifort_anglit_probability_bridge | anglit_logsf | scifort_anglit_logsf_f64 | scifort_anglit_logsf_vec_f64 |  | scifort_anglit_logsf_elementwise_f64 | anglit.logsf |
| scifort_anglit_probability_bridge | anglit_pdf | scifort_anglit_pdf_f64 | scifort_anglit_pdf_vec_f64 |  | scifort_anglit_pdf_elementwise_f64 | anglit.pdf |
| scifort_anglit_probability_bridge | anglit_ppf | scifort_anglit_ppf_f64 | scifort_anglit_ppf_vec_f64 |  | scifort_anglit_ppf_elementwise_f64 | anglit.ppf |
| scifort_anglit_probability_bridge | anglit_sf | scifort_anglit_sf_f64 | scifort_anglit_sf_vec_f64 |  | scifort_anglit_sf_elementwise_f64 | anglit.sf |
| scifort_arcsine_probability_bridge | arcsine_cdf | scifort_arcsine_cdf_f64 | scifort_arcsine_cdf_vec_f64 |  | scifort_arcsine_cdf_elementwise_f64 | arcsine.cdf |
| scifort_arcsine_probability_bridge | arcsine_isf | scifort_arcsine_isf_f64 | scifort_arcsine_isf_vec_f64 |  | scifort_arcsine_isf_elementwise_f64 | arcsine.isf |
| scifort_arcsine_probability_bridge | arcsine_logcdf | scifort_arcsine_logcdf_f64 | scifort_arcsine_logcdf_vec_f64 |  | scifort_arcsine_logcdf_elementwise_f64 | arcsine.logcdf |
| scifort_arcsine_probability_bridge | arcsine_logpdf | scifort_arcsine_logpdf_f64 | scifort_arcsine_logpdf_vec_f64 |  | scifort_arcsine_logpdf_elementwise_f64 | arcsine.logpdf |
| scifort_arcsine_probability_bridge | arcsine_logsf | scifort_arcsine_logsf_f64 | scifort_arcsine_logsf_vec_f64 |  | scifort_arcsine_logsf_elementwise_f64 | arcsine.logsf |
| scifort_arcsine_probability_bridge | arcsine_pdf | scifort_arcsine_pdf_f64 | scifort_arcsine_pdf_vec_f64 |  | scifort_arcsine_pdf_elementwise_f64 | arcsine.pdf |
| scifort_arcsine_probability_bridge | arcsine_ppf | scifort_arcsine_ppf_f64 | scifort_arcsine_ppf_vec_f64 |  | scifort_arcsine_ppf_elementwise_f64 | arcsine.ppf |
| scifort_arcsine_probability_bridge | arcsine_sf | scifort_arcsine_sf_f64 | scifort_arcsine_sf_vec_f64 |  | scifort_arcsine_sf_elementwise_f64 | arcsine.sf |
| scifort_argus_probability_bridge | argus_cdf | scifort_argus_cdf_f64 | scifort_argus_cdf_vec_f64 |  | scifort_argus_cdf_elementwise_f64 | argus.cdf |
| scifort_argus_probability_bridge | argus_isf | scifort_argus_isf_f64 | scifort_argus_isf_vec_f64 |  | scifort_argus_isf_elementwise_f64 | argus.isf |
| scifort_argus_probability_bridge | argus_logcdf | scifort_argus_logcdf_f64 | scifort_argus_logcdf_vec_f64 |  | scifort_argus_logcdf_elementwise_f64 | argus.logcdf |
| scifort_argus_probability_bridge | argus_logpdf | scifort_argus_logpdf_f64 | scifort_argus_logpdf_vec_f64 |  | scifort_argus_logpdf_elementwise_f64 | argus.logpdf |
| scifort_argus_probability_bridge | argus_logsf | scifort_argus_logsf_f64 | scifort_argus_logsf_vec_f64 |  | scifort_argus_logsf_elementwise_f64 | argus.logsf |
| scifort_argus_probability_bridge | argus_pdf | scifort_argus_pdf_f64 | scifort_argus_pdf_vec_f64 |  | scifort_argus_pdf_elementwise_f64 | argus.pdf |
| scifort_argus_probability_bridge | argus_ppf | scifort_argus_ppf_f64 | scifort_argus_ppf_vec_f64 |  | scifort_argus_ppf_elementwise_f64 | argus.ppf |
| scifort_argus_probability_bridge | argus_sf | scifort_argus_sf_f64 | scifort_argus_sf_vec_f64 |  | scifort_argus_sf_elementwise_f64 | argus.sf |
| scifort_associated_legendre_values_bridge | values_assoc_legendre_p |  |  | scifort_assoc_legendre_p_f64 |  | associated_legendre_values.assoc_legendre_p |
| scifort_associated_legendre_values_bridge | values_assoc_legendre_p_all |  |  | scifort_assoc_legendre_p_all_f64 |  | associated_legendre_values.assoc_legendre_p_all |
| scifort_associated_legendre_values_bridge | values_assoc_legendre_p_derivatives |  |  | scifort_assoc_legendre_p_derivatives_f64 |  | associated_legendre_values.assoc_legendre_p_derivatives |
| scifort_associated_legendre_values_bridge | values_legendre_p |  |  | scifort_legendre_p_f64 |  | associated_legendre_values.legendre_p |
| scifort_associated_legendre_values_bridge | values_legendre_p_all |  |  | scifort_legendre_p_all_f64 |  | associated_legendre_values.legendre_p_all |
| scifort_associated_legendre_values_bridge | values_legendre_p_derivatives |  |  | scifort_legendre_p_derivatives_f64 |  | associated_legendre_values.legendre_p_derivatives |
| scifort_associated_legendre_values_bridge | values_lpmv |  |  | scifort_lpmv_f64 |  | associated_legendre_values.lpmv |
| scifort_associated_legendre_values_bridge | values_lqmn |  |  | scifort_lqmn_f64 |  | associated_legendre_values.lqmn |
| scifort_associated_legendre_values_bridge | values_lqn |  |  | scifort_lqn_f64 |  | associated_legendre_values.lqn |
| scifort_associated_legendre_values_bridge | values_sph_harm_y |  |  | scifort_sph_harm_y_f64 |  | associated_legendre_values.sph_harm_y |
| scifort_associated_legendre_values_bridge | values_sph_harm_y_all |  |  | scifort_sph_harm_y_all_f64 |  | associated_legendre_values.sph_harm_y_all |
| scifort_associated_legendre_values_bridge | values_sph_harm_y_derivatives |  |  | scifort_sph_harm_y_derivatives_f64 |  | associated_legendre_values.sph_harm_y_derivatives |
| scifort_associated_legendre_values_bridge | values_sph_legendre_p |  |  | scifort_sph_legendre_p_f64 |  | associated_legendre_values.sph_legendre_p |
| scifort_associated_legendre_values_bridge | values_sph_legendre_p_all |  |  | scifort_sph_legendre_p_all_f64 |  | associated_legendre_values.sph_legendre_p_all |
| scifort_associated_legendre_values_bridge | values_sph_legendre_p_derivatives |  |  | scifort_sph_legendre_p_derivatives_f64 |  | associated_legendre_values.sph_legendre_p_derivatives |
| scifort_association_bridge | slices_brunnermunzel |  |  | scifort_brunnermunzel_slices_f64 |  | association_slices.brunnermunzel |
| scifort_association_bridge | slices_chatterjeexi |  |  | scifort_chatterjeexi_slices_f64 |  | association_slices.chatterjeexi |
| scifort_association_bridge | slices_chatterjeexi_random |  |  | scifort_chatterjeexi_random_slices_f64 |  | association_slices.chatterjeexi_random |
| scifort_association_bridge | slices_kendalltau |  |  | scifort_kendalltau_slices_f64 |  | association_slices.kendalltau |
| scifort_association_bridge | slices_linregress |  |  | scifort_linregress_slices_f64 |  | association_slices.linregress |
| scifort_association_bridge | slices_page_trend_test |  |  | scifort_page_trend_test_slices_f64 |  | association_slices.page_trend_test |
| scifort_association_bridge | slices_pointbiserialr |  |  | scifort_pointbiserialr_slices_f64 |  | association_slices.pointbiserialr |
| scifort_association_bridge | slices_siegelslopes |  |  | scifort_siegelslopes_slices_f64 |  | association_slices.siegelslopes |
| scifort_association_bridge | slices_somersd |  |  | scifort_somersd_slices_f64 |  | association_slices.somersd |
| scifort_association_bridge | slices_somersd_table |  |  | scifort_somersd_table_slices_f64 |  | association_slices.somersd_table |
| scifort_association_bridge | slices_spearmanrho |  |  | scifort_spearmanrho_slices_f64 |  | association_slices.spearmanrho |
| scifort_association_bridge | slices_spearmanrho_random |  |  | scifort_spearmanrho_random_slices_f64 |  | association_slices.spearmanrho_random |
| scifort_association_bridge | slices_theilslopes |  |  | scifort_theilslopes_slices_f64 |  | association_slices.theilslopes |
| scifort_association_bridge | slices_weightedtau |  |  | scifort_weightedtau_slices_f64 |  | association_slices.weightedtau |
| scifort_bernoulli_probability_bridge | bernoulli_cdf | scifort_bernoulli_cdf_f64 | scifort_bernoulli_cdf_vec_f64 |  | scifort_bernoulli_cdf_elementwise_f64 | bernoulli.cdf |
| scifort_bernoulli_probability_bridge | bernoulli_isf | scifort_bernoulli_isf_f64 | scifort_bernoulli_isf_vec_f64 |  | scifort_bernoulli_isf_elementwise_f64 | bernoulli.isf |
| scifort_bernoulli_probability_bridge | bernoulli_logcdf | scifort_bernoulli_logcdf_f64 | scifort_bernoulli_logcdf_vec_f64 |  | scifort_bernoulli_logcdf_elementwise_f64 | bernoulli.logcdf |
| scifort_bernoulli_probability_bridge | bernoulli_logpmf | scifort_bernoulli_logpmf_f64 | scifort_bernoulli_logpmf_vec_f64 |  | scifort_bernoulli_logpmf_elementwise_f64 | bernoulli.logpmf |
| scifort_bernoulli_probability_bridge | bernoulli_logsf | scifort_bernoulli_logsf_f64 | scifort_bernoulli_logsf_vec_f64 |  | scifort_bernoulli_logsf_elementwise_f64 | bernoulli.logsf |
| scifort_bernoulli_probability_bridge | bernoulli_pmf | scifort_bernoulli_pmf_f64 | scifort_bernoulli_pmf_vec_f64 |  | scifort_bernoulli_pmf_elementwise_f64 | bernoulli.pmf |
| scifort_bernoulli_probability_bridge | bernoulli_ppf | scifort_bernoulli_ppf_f64 | scifort_bernoulli_ppf_vec_f64 |  | scifort_bernoulli_ppf_elementwise_f64 | bernoulli.ppf |
| scifort_bernoulli_probability_bridge | bernoulli_sf | scifort_bernoulli_sf_f64 | scifort_bernoulli_sf_vec_f64 |  | scifort_bernoulli_sf_elementwise_f64 | bernoulli.sf |
| scifort_bessel_derivatives_bridge | values_ivp |  |  | scifort_ivp_f64 |  | bessel_derivatives.ivp |
| scifort_bessel_derivatives_bridge | values_ivp_array |  |  | scifort_ivp_array_f64 |  | bessel_derivatives.ivp_array |
| scifort_bessel_derivatives_bridge | values_jvp |  |  | scifort_jvp_f64 |  | bessel_derivatives.jvp |
| scifort_bessel_derivatives_bridge | values_jvp_array |  |  | scifort_jvp_array_f64 |  | bessel_derivatives.jvp_array |
| scifort_bessel_derivatives_bridge | values_kvp |  |  | scifort_kvp_f64 |  | bessel_derivatives.kvp |
| scifort_bessel_derivatives_bridge | values_kvp_array |  |  | scifort_kvp_array_f64 |  | bessel_derivatives.kvp_array |
| scifort_bessel_derivatives_bridge | values_yvp |  |  | scifort_yvp_f64 |  | bessel_derivatives.yvp |
| scifort_bessel_derivatives_bridge | values_yvp_array |  |  | scifort_yvp_array_f64 |  | bessel_derivatives.yvp_array |
| scifort_bessel_integrals_bridge | values_it2i0k0 |  |  | scifort_it2i0k0_f64 |  | bessel_integrals.it2i0k0 |
| scifort_bessel_integrals_bridge | values_it2i0k0_array |  |  | scifort_it2i0k0_array_f64 |  | bessel_integrals.it2i0k0_array |
| scifort_bessel_integrals_bridge | values_it2j0y0 |  |  | scifort_it2j0y0_f64 |  | bessel_integrals.it2j0y0 |
| scifort_bessel_integrals_bridge | values_it2j0y0_array |  |  | scifort_it2j0y0_array_f64 |  | bessel_integrals.it2j0y0_array |
| scifort_bessel_integrals_bridge | values_iti0k0 |  |  | scifort_iti0k0_f64 |  | bessel_integrals.iti0k0 |
| scifort_bessel_integrals_bridge | values_iti0k0_array |  |  | scifort_iti0k0_array_f64 |  | bessel_integrals.iti0k0_array |
| scifort_bessel_integrals_bridge | values_itj0y0 |  |  | scifort_itj0y0_f64 |  | bessel_integrals.itj0y0 |
| scifort_bessel_integrals_bridge | values_itj0y0_array |  |  | scifort_itj0y0_array_f64 |  | bessel_integrals.itj0y0_array |
| scifort_bessel_misc_values_bridge | values_besselpoly |  |  | scifort_besselpoly_f64 |  | bessel_misc_values.besselpoly |
| scifort_bessel_misc_values_bridge | values_besselpoly_array |  |  | scifort_besselpoly_array_f64 |  | bessel_misc_values.besselpoly_array |
| scifort_bessel_misc_values_bridge | values_lmbda |  |  | scifort_lmbda_f64 |  | bessel_misc_values.lmbda |
| scifort_bessel_zeros | bessel_zeros_status_invalid_argument |  |  |  |  |  |
| scifort_bessel_zeros | bessel_zeros_status_numerical_failure |  |  |  |  |  |
| scifort_bessel_zeros | bessel_zeros_status_success |  |  |  |  |  |
| scifort_bessel_zeros | jn_zeros |  |  | scifort_jn_zeros_f64 |  | bessel_zeros.jn_zeros |
| scifort_bessel_zeros | jnjnp_zeros |  |  | scifort_jnjnp_zeros_f64 |  | bessel_zeros.jnjnp_zeros |
| scifort_bessel_zeros | jnp_zeros |  |  | scifort_jnp_zeros_f64 |  | bessel_zeros.jnp_zeros |
| scifort_bessel_zeros | jnyn_zeros |  |  | scifort_jnyn_zeros_f64 |  | bessel_zeros.jnyn_zeros |
| scifort_bessel_zeros | y0_zeros |  |  | scifort_complex_y0_zeros_f64 |  | complex_bessel_zeros.y0_zeros |
| scifort_bessel_zeros | y1_zeros |  |  | scifort_complex_y1_zeros_f64 |  | complex_bessel_zeros.y1_zeros |
| scifort_bessel_zeros | y1p_zeros |  |  | scifort_complex_y1p_zeros_f64 |  | complex_bessel_zeros.y1p_zeros |
| scifort_bessel_zeros | yn_zeros |  |  | scifort_yn_zeros_f64 |  | bessel_zeros.yn_zeros |
| scifort_bessel_zeros | ynp_zeros |  |  | scifort_ynp_zeros_f64 |  | bessel_zeros.ynp_zeros |
| scifort_beta | beta_cdf | scifort_beta_cdf_f64 | scifort_beta_cdf_vec_f64 |  | scifort_beta_cdf_elementwise_f64 | beta.cdf |
| scifort_beta | beta_isf | scifort_beta_isf_f64 | scifort_beta_isf_vec_f64 |  | scifort_beta_isf_elementwise_f64 | beta.isf |
| scifort_beta | beta_logcdf | scifort_beta_logcdf_f64 | scifort_beta_logcdf_vec_f64 |  | scifort_beta_logcdf_elementwise_f64 | beta.logcdf |
| scifort_beta | beta_logpdf | scifort_beta_logpdf_f64 | scifort_beta_logpdf_vec_f64 |  | scifort_beta_logpdf_elementwise_f64 | beta.logpdf |
| scifort_beta | beta_logsf | scifort_beta_logsf_f64 | scifort_beta_logsf_vec_f64 |  | scifort_beta_logsf_elementwise_f64 | beta.logsf |
| scifort_beta | beta_pdf | scifort_beta_pdf_f64 | scifort_beta_pdf_vec_f64 |  | scifort_beta_pdf_elementwise_f64 | beta.pdf |
| scifort_beta | beta_ppf | scifort_beta_ppf_f64 | scifort_beta_ppf_vec_f64 |  | scifort_beta_ppf_elementwise_f64 | beta.ppf |
| scifort_beta | beta_sf | scifort_beta_sf_f64 | scifort_beta_sf_vec_f64 |  | scifort_beta_sf_elementwise_f64 | beta.sf |
| scifort_beta_pairs_bridge | pairs_beta_inverse_xy |  |  | scifort_beta_inverse_xy_f64 |  | beta_pairs.beta_inverse_xy |
| scifort_beta_pairs_bridge | pairs_beta_inverse_xy_array |  |  | scifort_beta_inverse_xy_array_f64 |  | beta_pairs.beta_inverse_xy_array |
| scifort_beta_pairs_bridge | pairs_incomplete_beta_xy |  |  | scifort_incomplete_beta_xy_f64 |  | beta_pairs.incomplete_beta_xy |
| scifort_beta_pairs_bridge | pairs_incomplete_beta_xy_array |  |  | scifort_incomplete_beta_xy_array_f64 |  | beta_pairs.incomplete_beta_xy_array |
| scifort_betabinom_probability_bridge | betabinom_cdf | scifort_betabinom_cdf_f64 | scifort_betabinom_cdf_vec_f64 |  | scifort_betabinom_cdf_elementwise_f64 | betabinom.cdf |
| scifort_betabinom_probability_bridge | betabinom_isf | scifort_betabinom_isf_f64 | scifort_betabinom_isf_vec_f64 |  | scifort_betabinom_isf_elementwise_f64 | betabinom.isf |
| scifort_betabinom_probability_bridge | betabinom_logcdf | scifort_betabinom_logcdf_f64 | scifort_betabinom_logcdf_vec_f64 |  | scifort_betabinom_logcdf_elementwise_f64 | betabinom.logcdf |
| scifort_betabinom_probability_bridge | betabinom_logpmf | scifort_betabinom_logpmf_f64 | scifort_betabinom_logpmf_vec_f64 |  | scifort_betabinom_logpmf_elementwise_f64 | betabinom.logpmf |
| scifort_betabinom_probability_bridge | betabinom_logsf | scifort_betabinom_logsf_f64 | scifort_betabinom_logsf_vec_f64 |  | scifort_betabinom_logsf_elementwise_f64 | betabinom.logsf |
| scifort_betabinom_probability_bridge | betabinom_pmf | scifort_betabinom_pmf_f64 | scifort_betabinom_pmf_vec_f64 |  | scifort_betabinom_pmf_elementwise_f64 | betabinom.pmf |
| scifort_betabinom_probability_bridge | betabinom_ppf | scifort_betabinom_ppf_f64 | scifort_betabinom_ppf_vec_f64 |  | scifort_betabinom_ppf_elementwise_f64 | betabinom.ppf |
| scifort_betabinom_probability_bridge | betabinom_sf | scifort_betabinom_sf_f64 | scifort_betabinom_sf_vec_f64 |  | scifort_betabinom_sf_elementwise_f64 | betabinom.sf |
| scifort_betanbinom_probability_bridge | betanbinom_cdf | scifort_betanbinom_cdf_f64 | scifort_betanbinom_cdf_vec_f64 |  | scifort_betanbinom_cdf_elementwise_f64 | betanbinom.cdf |
| scifort_betanbinom_probability_bridge | betanbinom_isf | scifort_betanbinom_isf_f64 | scifort_betanbinom_isf_vec_f64 |  | scifort_betanbinom_isf_elementwise_f64 | betanbinom.isf |
| scifort_betanbinom_probability_bridge | betanbinom_logcdf | scifort_betanbinom_logcdf_f64 | scifort_betanbinom_logcdf_vec_f64 |  | scifort_betanbinom_logcdf_elementwise_f64 | betanbinom.logcdf |
| scifort_betanbinom_probability_bridge | betanbinom_logpmf | scifort_betanbinom_logpmf_f64 | scifort_betanbinom_logpmf_vec_f64 |  | scifort_betanbinom_logpmf_elementwise_f64 | betanbinom.logpmf |
| scifort_betanbinom_probability_bridge | betanbinom_logsf | scifort_betanbinom_logsf_f64 | scifort_betanbinom_logsf_vec_f64 |  | scifort_betanbinom_logsf_elementwise_f64 | betanbinom.logsf |
| scifort_betanbinom_probability_bridge | betanbinom_pmf | scifort_betanbinom_pmf_f64 | scifort_betanbinom_pmf_vec_f64 |  | scifort_betanbinom_pmf_elementwise_f64 | betanbinom.pmf |
| scifort_betanbinom_probability_bridge | betanbinom_ppf | scifort_betanbinom_ppf_f64 | scifort_betanbinom_ppf_vec_f64 |  | scifort_betanbinom_ppf_elementwise_f64 | betanbinom.ppf |
| scifort_betanbinom_probability_bridge | betanbinom_sf | scifort_betanbinom_sf_f64 | scifort_betanbinom_sf_vec_f64 |  | scifort_betanbinom_sf_elementwise_f64 | betanbinom.sf |
| scifort_betaprime_probability_bridge | betaprime_cdf | scifort_betaprime_cdf_f64 | scifort_betaprime_cdf_vec_f64 |  | scifort_betaprime_cdf_elementwise_f64 | betaprime.cdf |
| scifort_betaprime_probability_bridge | betaprime_isf | scifort_betaprime_isf_f64 | scifort_betaprime_isf_vec_f64 |  | scifort_betaprime_isf_elementwise_f64 | betaprime.isf |
| scifort_betaprime_probability_bridge | betaprime_logcdf | scifort_betaprime_logcdf_f64 | scifort_betaprime_logcdf_vec_f64 |  | scifort_betaprime_logcdf_elementwise_f64 | betaprime.logcdf |
| scifort_betaprime_probability_bridge | betaprime_logpdf | scifort_betaprime_logpdf_f64 | scifort_betaprime_logpdf_vec_f64 |  | scifort_betaprime_logpdf_elementwise_f64 | betaprime.logpdf |
| scifort_betaprime_probability_bridge | betaprime_logsf | scifort_betaprime_logsf_f64 | scifort_betaprime_logsf_vec_f64 |  | scifort_betaprime_logsf_elementwise_f64 | betaprime.logsf |
| scifort_betaprime_probability_bridge | betaprime_pdf | scifort_betaprime_pdf_f64 | scifort_betaprime_pdf_vec_f64 |  | scifort_betaprime_pdf_elementwise_f64 | betaprime.pdf |
| scifort_betaprime_probability_bridge | betaprime_ppf | scifort_betaprime_ppf_f64 | scifort_betaprime_ppf_vec_f64 |  | scifort_betaprime_ppf_elementwise_f64 | betaprime.ppf |
| scifort_betaprime_probability_bridge | betaprime_sf | scifort_betaprime_sf_f64 | scifort_betaprime_sf_vec_f64 |  | scifort_betaprime_sf_elementwise_f64 | betaprime.sf |
| scifort_binned_statistic_bridge | binned_1d |  |  | scifort_binned_statistic_1d_f64 |  | binned_statistics_slices.binned_1d |
| scifort_binned_statistic_bridge | binned_1d_callback |  |  | scifort_binned_statistic_1d_callback_f64 |  | binned_statistics_slices.binned_1d_callback |
| scifort_binned_statistic_bridge | binned_2d |  |  | scifort_binned_statistic_2d_f64 |  | binned_statistics_slices.binned_2d |
| scifort_binned_statistic_bridge | binned_2d_callback |  |  | scifort_binned_statistic_2d_callback_f64 |  | binned_statistics_slices.binned_2d_callback |
| scifort_binned_statistic_bridge | binned_dd |  |  | scifort_binned_statistic_dd_f64 |  | binned_statistics_slices.binned_dd |
| scifort_binned_statistic_bridge | binned_dd_callback |  |  | scifort_binned_statistic_dd_callback_f64 |  | binned_statistics_slices.binned_dd_callback |
| scifort_binomial_probability_bridge | binomial_cdf | scifort_binomial_cdf_f64 | scifort_binomial_cdf_vec_f64 |  | scifort_binomial_cdf_elementwise_f64 | binomial.cdf |
| scifort_binomial_probability_bridge | binomial_isf | scifort_binomial_isf_f64 | scifort_binomial_isf_vec_f64 |  | scifort_binomial_isf_elementwise_f64 | binomial.isf |
| scifort_binomial_probability_bridge | binomial_logcdf | scifort_binomial_logcdf_f64 | scifort_binomial_logcdf_vec_f64 |  | scifort_binomial_logcdf_elementwise_f64 | binomial.logcdf |
| scifort_binomial_probability_bridge | binomial_logpmf | scifort_binomial_logpmf_f64 | scifort_binomial_logpmf_vec_f64 |  | scifort_binomial_logpmf_elementwise_f64 | binomial.logpmf |
| scifort_binomial_probability_bridge | binomial_logsf | scifort_binomial_logsf_f64 | scifort_binomial_logsf_vec_f64 |  | scifort_binomial_logsf_elementwise_f64 | binomial.logsf |
| scifort_binomial_probability_bridge | binomial_pmf | scifort_binomial_pmf_f64 | scifort_binomial_pmf_vec_f64 |  | scifort_binomial_pmf_elementwise_f64 | binomial.pmf |
| scifort_binomial_probability_bridge | binomial_ppf | scifort_binomial_ppf_f64 | scifort_binomial_ppf_vec_f64 |  | scifort_binomial_ppf_elementwise_f64 | binomial.ppf |
| scifort_binomial_probability_bridge | binomial_sf | scifort_binomial_sf_f64 | scifort_binomial_sf_vec_f64 |  | scifort_binomial_sf_elementwise_f64 | binomial.sf |
| scifort_block_diag_bridge | block_complex |  |  | scifort_block_create_c128 |  | block_diagonal.block_complex |
| scifort_block_diag_bridge | block_diag_complex_2 |  |  | scifort_block_diag_complex_r2 |  | block_diagonal.block_diag_complex_2 |
| scifort_block_diag_bridge | block_diag_complex_3 |  |  | scifort_block_diag_complex_r3 |  | block_diagonal.block_diag_complex_3 |
| scifort_block_diag_bridge | block_diag_i32_2 |  |  | scifort_block_diag_i32_r2 |  | block_diagonal.block_diag_i32_2 |
| scifort_block_diag_bridge | block_diag_i32_3 |  |  | scifort_block_diag_i32_r3 |  | block_diagonal.block_diag_i32_3 |
| scifort_block_diag_bridge | block_diag_i64_2 |  |  | scifort_block_diag_i64_r2 |  | block_diagonal.block_diag_i64_2 |
| scifort_block_diag_bridge | block_diag_i64_3 |  |  | scifort_block_diag_i64_r3 |  | block_diagonal.block_diag_i64_3 |
| scifort_block_diag_bridge | block_diag_real_2 |  |  | scifort_block_diag_real_r2 |  | block_diagonal.block_diag_real_2 |
| scifort_block_diag_bridge | block_diag_real_3 |  |  | scifort_block_diag_real_r3 |  | block_diagonal.block_diag_real_3 |
| scifort_block_diag_bridge | block_i32 |  |  | scifort_block_create_i32 |  | block_diagonal.block_i32 |
| scifort_block_diag_bridge | block_i64 |  |  | scifort_block_create_i64 |  | block_diagonal.block_i64 |
| scifort_block_diag_bridge | block_real |  |  | scifort_block_create_f64 |  | block_diagonal.block_real |
| scifort_block_diag_bridge | block_release |  |  | scifort_block_release |  | block_diagonal.block_release |
| scifort_block_diag_bridge | blocks_shape |  |  | scifort_block_shape |  | block_diagonal.blocks_shape |
| scifort_boltzmann_probability_bridge | boltzmann_cdf | scifort_boltzmann_cdf_f64 | scifort_boltzmann_cdf_vec_f64 |  | scifort_boltzmann_cdf_elementwise_f64 | boltzmann.cdf |
| scifort_boltzmann_probability_bridge | boltzmann_isf | scifort_boltzmann_isf_f64 | scifort_boltzmann_isf_vec_f64 |  | scifort_boltzmann_isf_elementwise_f64 | boltzmann.isf |
| scifort_boltzmann_probability_bridge | boltzmann_logcdf | scifort_boltzmann_logcdf_f64 | scifort_boltzmann_logcdf_vec_f64 |  | scifort_boltzmann_logcdf_elementwise_f64 | boltzmann.logcdf |
| scifort_boltzmann_probability_bridge | boltzmann_logpmf | scifort_boltzmann_logpmf_f64 | scifort_boltzmann_logpmf_vec_f64 |  | scifort_boltzmann_logpmf_elementwise_f64 | boltzmann.logpmf |
| scifort_boltzmann_probability_bridge | boltzmann_logsf | scifort_boltzmann_logsf_f64 | scifort_boltzmann_logsf_vec_f64 |  | scifort_boltzmann_logsf_elementwise_f64 | boltzmann.logsf |
| scifort_boltzmann_probability_bridge | boltzmann_pmf | scifort_boltzmann_pmf_f64 | scifort_boltzmann_pmf_vec_f64 |  | scifort_boltzmann_pmf_elementwise_f64 | boltzmann.pmf |
| scifort_boltzmann_probability_bridge | boltzmann_ppf | scifort_boltzmann_ppf_f64 | scifort_boltzmann_ppf_vec_f64 |  | scifort_boltzmann_ppf_elementwise_f64 | boltzmann.ppf |
| scifort_boltzmann_probability_bridge | boltzmann_sf | scifort_boltzmann_sf_f64 | scifort_boltzmann_sf_vec_f64 |  | scifort_boltzmann_sf_elementwise_f64 | boltzmann.sf |
| scifort_bradford_probability_bridge | bradford_cdf | scifort_bradford_cdf_f64 | scifort_bradford_cdf_vec_f64 |  | scifort_bradford_cdf_elementwise_f64 | bradford.cdf |
| scifort_bradford_probability_bridge | bradford_isf | scifort_bradford_isf_f64 | scifort_bradford_isf_vec_f64 |  | scifort_bradford_isf_elementwise_f64 | bradford.isf |
| scifort_bradford_probability_bridge | bradford_logcdf | scifort_bradford_logcdf_f64 | scifort_bradford_logcdf_vec_f64 |  | scifort_bradford_logcdf_elementwise_f64 | bradford.logcdf |
| scifort_bradford_probability_bridge | bradford_logpdf | scifort_bradford_logpdf_f64 | scifort_bradford_logpdf_vec_f64 |  | scifort_bradford_logpdf_elementwise_f64 | bradford.logpdf |
| scifort_bradford_probability_bridge | bradford_logsf | scifort_bradford_logsf_f64 | scifort_bradford_logsf_vec_f64 |  | scifort_bradford_logsf_elementwise_f64 | bradford.logsf |
| scifort_bradford_probability_bridge | bradford_pdf | scifort_bradford_pdf_f64 | scifort_bradford_pdf_vec_f64 |  | scifort_bradford_pdf_elementwise_f64 | bradford.pdf |
| scifort_bradford_probability_bridge | bradford_ppf | scifort_bradford_ppf_f64 | scifort_bradford_ppf_vec_f64 |  | scifort_bradford_ppf_elementwise_f64 | bradford.ppf |
| scifort_bradford_probability_bridge | bradford_sf | scifort_bradford_sf_f64 | scifort_bradford_sf_vec_f64 |  | scifort_bradford_sf_elementwise_f64 | bradford.sf |
| scifort_burr12_probability_bridge | burr12_cdf | scifort_burr12_cdf_f64 | scifort_burr12_cdf_vec_f64 |  | scifort_burr12_cdf_elementwise_f64 | burr12.cdf |
| scifort_burr12_probability_bridge | burr12_isf | scifort_burr12_isf_f64 | scifort_burr12_isf_vec_f64 |  | scifort_burr12_isf_elementwise_f64 | burr12.isf |
| scifort_burr12_probability_bridge | burr12_logcdf | scifort_burr12_logcdf_f64 | scifort_burr12_logcdf_vec_f64 |  | scifort_burr12_logcdf_elementwise_f64 | burr12.logcdf |
| scifort_burr12_probability_bridge | burr12_logpdf | scifort_burr12_logpdf_f64 | scifort_burr12_logpdf_vec_f64 |  | scifort_burr12_logpdf_elementwise_f64 | burr12.logpdf |
| scifort_burr12_probability_bridge | burr12_logsf | scifort_burr12_logsf_f64 | scifort_burr12_logsf_vec_f64 |  | scifort_burr12_logsf_elementwise_f64 | burr12.logsf |
| scifort_burr12_probability_bridge | burr12_pdf | scifort_burr12_pdf_f64 | scifort_burr12_pdf_vec_f64 |  | scifort_burr12_pdf_elementwise_f64 | burr12.pdf |
| scifort_burr12_probability_bridge | burr12_ppf | scifort_burr12_ppf_f64 | scifort_burr12_ppf_vec_f64 |  | scifort_burr12_ppf_elementwise_f64 | burr12.ppf |
| scifort_burr12_probability_bridge | burr12_sf | scifort_burr12_sf_f64 | scifort_burr12_sf_vec_f64 |  | scifort_burr12_sf_elementwise_f64 | burr12.sf |
| scifort_burr_probability_bridge | burr_cdf | scifort_burr_cdf_f64 | scifort_burr_cdf_vec_f64 |  | scifort_burr_cdf_elementwise_f64 | burr.cdf |
| scifort_burr_probability_bridge | burr_isf | scifort_burr_isf_f64 | scifort_burr_isf_vec_f64 |  | scifort_burr_isf_elementwise_f64 | burr.isf |
| scifort_burr_probability_bridge | burr_logcdf | scifort_burr_logcdf_f64 | scifort_burr_logcdf_vec_f64 |  | scifort_burr_logcdf_elementwise_f64 | burr.logcdf |
| scifort_burr_probability_bridge | burr_logpdf | scifort_burr_logpdf_f64 | scifort_burr_logpdf_vec_f64 |  | scifort_burr_logpdf_elementwise_f64 | burr.logpdf |
| scifort_burr_probability_bridge | burr_logsf | scifort_burr_logsf_f64 | scifort_burr_logsf_vec_f64 |  | scifort_burr_logsf_elementwise_f64 | burr.logsf |
| scifort_burr_probability_bridge | burr_pdf | scifort_burr_pdf_f64 | scifort_burr_pdf_vec_f64 |  | scifort_burr_pdf_elementwise_f64 | burr.pdf |
| scifort_burr_probability_bridge | burr_ppf | scifort_burr_ppf_f64 | scifort_burr_ppf_vec_f64 |  | scifort_burr_ppf_elementwise_f64 | burr.ppf |
| scifort_burr_probability_bridge | burr_sf | scifort_burr_sf_f64 | scifort_burr_sf_vec_f64 |  | scifort_burr_sf_elementwise_f64 | burr.sf |
| scifort_bvp_bridge | bvp_arrays |  |  | scifort_bvp_arrays_f64 |  | bvp.arrays |
| scifort_bvp_bridge | bvp_dense |  |  | scifort_bvp_dense_f64 |  | bvp.dense |
| scifort_bvp_bridge | bvp_destroy |  |  | scifort_bvp_destroy_f64 |  | bvp.destroy |
| scifort_bvp_bridge | bvp_info |  |  | scifort_bvp_info_f64 |  | bvp.info |
| scifort_bvp_bridge | bvp_message |  |  | scifort_bvp_message_f64 |  | bvp.message |
| scifort_bvp_bridge | bvp_solve |  |  | scifort_bvp_solve_f64 |  | bvp.solve |
| scifort_carlson_elliptic_values_bridge | values_elliprc |  |  | scifort_elliprc_f64 |  | carlson_elliptic_values.elliprc |
| scifort_carlson_elliptic_values_bridge | values_elliprc_array |  |  | scifort_elliprc_array_f64 |  | carlson_elliptic_values.elliprc_array |
| scifort_carlson_elliptic_values_bridge | values_elliprd |  |  | scifort_elliprd_f64 |  | carlson_elliptic_values.elliprd |
| scifort_carlson_elliptic_values_bridge | values_elliprd_array |  |  | scifort_elliprd_array_f64 |  | carlson_elliptic_values.elliprd_array |
| scifort_carlson_elliptic_values_bridge | values_elliprf |  |  | scifort_elliprf_f64 |  | carlson_elliptic_values.elliprf |
| scifort_carlson_elliptic_values_bridge | values_elliprf_array |  |  | scifort_elliprf_array_f64 |  | carlson_elliptic_values.elliprf_array |
| scifort_carlson_elliptic_values_bridge | values_elliprg |  |  | scifort_elliprg_f64 |  | carlson_elliptic_values.elliprg |
| scifort_carlson_elliptic_values_bridge | values_elliprg_array |  |  | scifort_elliprg_array_f64 |  | carlson_elliptic_values.elliprg_array |
| scifort_carlson_elliptic_values_bridge | values_elliprj |  |  | scifort_elliprj_f64 |  | carlson_elliptic_values.elliprj |
| scifort_carlson_elliptic_values_bridge | values_elliprj_array |  |  | scifort_elliprj_array_f64 |  | carlson_elliptic_values.elliprj_array |
| scifort_categorical_density_batch_bridge | density_dirichlet_logpdf |  |  | scifort_dirichlet_logpdf_batch_f64 |  | density_batch.dirichlet_logpdf |
| scifort_categorical_density_batch_bridge | density_dirichlet_multinomial_logpmf |  |  | scifort_dirichlet_multinomial_logpmf_batch_f64 |  | density_batch.dirichlet_multinomial_logpmf |
| scifort_categorical_density_batch_bridge | density_dirichlet_multinomial_pmf |  |  | scifort_dirichlet_multinomial_pmf_batch_f64 |  | density_batch.dirichlet_multinomial_pmf |
| scifort_categorical_density_batch_bridge | density_dirichlet_pdf |  |  | scifort_dirichlet_pdf_batch_f64 |  | density_batch.dirichlet_pdf |
| scifort_categorical_density_batch_bridge | density_multinomial_logpmf |  |  | scifort_multinomial_logpmf_batch_f64 |  | density_batch.multinomial_logpmf |
| scifort_categorical_density_batch_bridge | density_multinomial_pmf |  |  | scifort_multinomial_pmf_batch_f64 |  | density_batch.multinomial_pmf |
| scifort_categorical_density_batch_bridge | density_multivariate_hypergeom_logpmf |  |  | scifort_multivariate_hypergeom_logpmf_batch_f64 |  | density_batch.multivariate_hypergeom_logpmf |
| scifort_categorical_density_batch_bridge | density_multivariate_hypergeom_pmf |  |  | scifort_multivariate_hypergeom_pmf_batch_f64 |  | density_batch.multivariate_hypergeom_pmf |
| scifort_categorical_density_batch_bridge | density_random_table_logpmf |  |  | scifort_random_table_logpmf_batch_f64 |  | density_batch.random_table_logpmf |
| scifort_categorical_density_batch_bridge | density_random_table_pmf |  |  | scifort_random_table_pmf_batch_f64 |  | density_batch.random_table_pmf |
| scifort_categorical_density_batch_bridge | density_vonmises_fisher_logpdf |  |  | scifort_vonmises_fisher_logpdf_batch_f64 |  | density_batch.vonmises_fisher_logpdf |
| scifort_categorical_density_batch_bridge | density_vonmises_fisher_pdf |  |  | scifort_vonmises_fisher_pdf_batch_f64 |  | density_batch.vonmises_fisher_pdf |
| scifort_cauchy | cauchy_cdf | scifort_cauchy_cdf_f64 | scifort_cauchy_cdf_vec_f64 |  | scifort_cauchy_cdf_elementwise_f64 | cauchy.cdf |
| scifort_cauchy | cauchy_isf | scifort_cauchy_isf_f64 | scifort_cauchy_isf_vec_f64 |  | scifort_cauchy_isf_elementwise_f64 | cauchy.isf |
| scifort_cauchy | cauchy_logcdf | scifort_cauchy_logcdf_f64 | scifort_cauchy_logcdf_vec_f64 |  | scifort_cauchy_logcdf_elementwise_f64 | cauchy.logcdf |
| scifort_cauchy | cauchy_logpdf | scifort_cauchy_logpdf_f64 | scifort_cauchy_logpdf_vec_f64 |  | scifort_cauchy_logpdf_elementwise_f64 | cauchy.logpdf |
| scifort_cauchy | cauchy_logsf | scifort_cauchy_logsf_f64 | scifort_cauchy_logsf_vec_f64 |  | scifort_cauchy_logsf_elementwise_f64 | cauchy.logsf |
| scifort_cauchy | cauchy_pdf | scifort_cauchy_pdf_f64 | scifort_cauchy_pdf_vec_f64 |  | scifort_cauchy_pdf_elementwise_f64 | cauchy.pdf |
| scifort_cauchy | cauchy_ppf | scifort_cauchy_ppf_f64 | scifort_cauchy_ppf_vec_f64 |  | scifort_cauchy_ppf_elementwise_f64 | cauchy.ppf |
| scifort_cauchy | cauchy_sf | scifort_cauchy_sf_f64 | scifort_cauchy_sf_vec_f64 |  | scifort_cauchy_sf_elementwise_f64 | cauchy.sf |
| scifort_censored_bridge | censored_alpha_loglikelihood |  |  | scifort_alpha_censored_loglikelihood_f64 |  | censored_bridge.alpha_loglikelihood |
| scifort_censored_bridge | censored_alpha_nnlf |  |  | scifort_alpha_censored_nnlf_f64 |  | censored_bridge.alpha_nnlf |
| scifort_censored_bridge | censored_anglit_loglikelihood |  |  | scifort_anglit_censored_loglikelihood_f64 |  | censored_bridge.anglit_loglikelihood |
| scifort_censored_bridge | censored_anglit_nnlf |  |  | scifort_anglit_censored_nnlf_f64 |  | censored_bridge.anglit_nnlf |
| scifort_censored_bridge | censored_arcsine_loglikelihood |  |  | scifort_arcsine_censored_loglikelihood_f64 |  | censored_bridge.arcsine_loglikelihood |
| scifort_censored_bridge | censored_arcsine_nnlf |  |  | scifort_arcsine_censored_nnlf_f64 |  | censored_bridge.arcsine_nnlf |
| scifort_censored_bridge | censored_argus_loglikelihood |  |  | scifort_argus_censored_loglikelihood_f64 |  | censored_bridge.argus_loglikelihood |
| scifort_censored_bridge | censored_argus_nnlf |  |  | scifort_argus_censored_nnlf_f64 |  | censored_bridge.argus_nnlf |
| scifort_censored_bridge | censored_beta_loglikelihood |  |  | scifort_beta_censored_loglikelihood_f64 |  | censored_bridge.beta_loglikelihood |
| scifort_censored_bridge | censored_beta_nnlf |  |  | scifort_beta_censored_nnlf_f64 |  | censored_bridge.beta_nnlf |
| scifort_censored_bridge | censored_betaprime_loglikelihood |  |  | scifort_betaprime_censored_loglikelihood_f64 |  | censored_bridge.betaprime_loglikelihood |
| scifort_censored_bridge | censored_betaprime_nnlf |  |  | scifort_betaprime_censored_nnlf_f64 |  | censored_bridge.betaprime_nnlf |
| scifort_censored_bridge | censored_bradford_loglikelihood |  |  | scifort_bradford_censored_loglikelihood_f64 |  | censored_bridge.bradford_loglikelihood |
| scifort_censored_bridge | censored_bradford_nnlf |  |  | scifort_bradford_censored_nnlf_f64 |  | censored_bridge.bradford_nnlf |
| scifort_censored_bridge | censored_burr12_loglikelihood |  |  | scifort_burr12_censored_loglikelihood_f64 |  | censored_bridge.burr12_loglikelihood |
| scifort_censored_bridge | censored_burr12_nnlf |  |  | scifort_burr12_censored_nnlf_f64 |  | censored_bridge.burr12_nnlf |
| scifort_censored_bridge | censored_burr_loglikelihood |  |  | scifort_burr_censored_loglikelihood_f64 |  | censored_bridge.burr_loglikelihood |
| scifort_censored_bridge | censored_burr_nnlf |  |  | scifort_burr_censored_nnlf_f64 |  | censored_bridge.burr_nnlf |
| scifort_censored_bridge | censored_cauchy_loglikelihood |  |  | scifort_cauchy_censored_loglikelihood_f64 |  | censored_bridge.cauchy_loglikelihood |
| scifort_censored_bridge | censored_cauchy_nnlf |  |  | scifort_cauchy_censored_nnlf_f64 |  | censored_bridge.cauchy_nnlf |
| scifort_censored_bridge | censored_chi2_loglikelihood |  |  | scifort_chi2_censored_loglikelihood_f64 |  | censored_bridge.chi2_loglikelihood |
| scifort_censored_bridge | censored_chi2_nnlf |  |  | scifort_chi2_censored_nnlf_f64 |  | censored_bridge.chi2_nnlf |
| scifort_censored_bridge | censored_chi_loglikelihood |  |  | scifort_chi_censored_loglikelihood_f64 |  | censored_bridge.chi_loglikelihood |
| scifort_censored_bridge | censored_chi_nnlf |  |  | scifort_chi_censored_nnlf_f64 |  | censored_bridge.chi_nnlf |
| scifort_censored_bridge | censored_cosine_loglikelihood |  |  | scifort_cosine_censored_loglikelihood_f64 |  | censored_bridge.cosine_loglikelihood |
| scifort_censored_bridge | censored_cosine_nnlf |  |  | scifort_cosine_censored_nnlf_f64 |  | censored_bridge.cosine_nnlf |
| scifort_censored_bridge | censored_crystalball_loglikelihood |  |  | scifort_crystalball_censored_loglikelihood_f64 |  | censored_bridge.crystalball_loglikelihood |
| scifort_censored_bridge | censored_crystalball_nnlf |  |  | scifort_crystalball_censored_nnlf_f64 |  | censored_bridge.crystalball_nnlf |
| scifort_censored_bridge | censored_dgamma_loglikelihood |  |  | scifort_dgamma_censored_loglikelihood_f64 |  | censored_bridge.dgamma_loglikelihood |
| scifort_censored_bridge | censored_dgamma_nnlf |  |  | scifort_dgamma_censored_nnlf_f64 |  | censored_bridge.dgamma_nnlf |
| scifort_censored_bridge | censored_dpareto_lognorm_loglikelihood |  |  | scifort_dpareto_lognorm_censored_loglikelihood_f64 |  | censored_bridge.dpareto_lognorm_loglikelihood |
| scifort_censored_bridge | censored_dpareto_lognorm_nnlf |  |  | scifort_dpareto_lognorm_censored_nnlf_f64 |  | censored_bridge.dpareto_lognorm_nnlf |
| scifort_censored_bridge | censored_dweibull_loglikelihood |  |  | scifort_dweibull_censored_loglikelihood_f64 |  | censored_bridge.dweibull_loglikelihood |
| scifort_censored_bridge | censored_dweibull_nnlf |  |  | scifort_dweibull_censored_nnlf_f64 |  | censored_bridge.dweibull_nnlf |
| scifort_censored_bridge | censored_erlang_loglikelihood |  |  | scifort_erlang_censored_loglikelihood_f64 |  | censored_bridge.erlang_loglikelihood |
| scifort_censored_bridge | censored_erlang_nnlf |  |  | scifort_erlang_censored_nnlf_f64 |  | censored_bridge.erlang_nnlf |
| scifort_censored_bridge | censored_exponential_loglikelihood |  |  | scifort_exponential_censored_loglikelihood_f64 |  | censored_bridge.exponential_loglikelihood |
| scifort_censored_bridge | censored_exponential_nnlf |  |  | scifort_exponential_censored_nnlf_f64 |  | censored_bridge.exponential_nnlf |
| scifort_censored_bridge | censored_exponnorm_loglikelihood |  |  | scifort_exponnorm_censored_loglikelihood_f64 |  | censored_bridge.exponnorm_loglikelihood |
| scifort_censored_bridge | censored_exponnorm_nnlf |  |  | scifort_exponnorm_censored_nnlf_f64 |  | censored_bridge.exponnorm_nnlf |
| scifort_censored_bridge | censored_exponpow_loglikelihood |  |  | scifort_exponpow_censored_loglikelihood_f64 |  | censored_bridge.exponpow_loglikelihood |
| scifort_censored_bridge | censored_exponpow_nnlf |  |  | scifort_exponpow_censored_nnlf_f64 |  | censored_bridge.exponpow_nnlf |
| scifort_censored_bridge | censored_exponweib_loglikelihood |  |  | scifort_exponweib_censored_loglikelihood_f64 |  | censored_bridge.exponweib_loglikelihood |
| scifort_censored_bridge | censored_exponweib_nnlf |  |  | scifort_exponweib_censored_nnlf_f64 |  | censored_bridge.exponweib_nnlf |
| scifort_censored_bridge | censored_f_loglikelihood |  |  | scifort_f_censored_loglikelihood_f64 |  | censored_bridge.f_loglikelihood |
| scifort_censored_bridge | censored_f_nnlf |  |  | scifort_f_censored_nnlf_f64 |  | censored_bridge.f_nnlf |
| scifort_censored_bridge | censored_fatiguelife_loglikelihood |  |  | scifort_fatiguelife_censored_loglikelihood_f64 |  | censored_bridge.fatiguelife_loglikelihood |
| scifort_censored_bridge | censored_fatiguelife_nnlf |  |  | scifort_fatiguelife_censored_nnlf_f64 |  | censored_bridge.fatiguelife_nnlf |
| scifort_censored_bridge | censored_fisk_loglikelihood |  |  | scifort_fisk_censored_loglikelihood_f64 |  | censored_bridge.fisk_loglikelihood |
| scifort_censored_bridge | censored_fisk_nnlf |  |  | scifort_fisk_censored_nnlf_f64 |  | censored_bridge.fisk_nnlf |
| scifort_censored_bridge | censored_foldcauchy_loglikelihood |  |  | scifort_foldcauchy_censored_loglikelihood_f64 |  | censored_bridge.foldcauchy_loglikelihood |
| scifort_censored_bridge | censored_foldcauchy_nnlf |  |  | scifort_foldcauchy_censored_nnlf_f64 |  | censored_bridge.foldcauchy_nnlf |
| scifort_censored_bridge | censored_foldnorm_loglikelihood |  |  | scifort_foldnorm_censored_loglikelihood_f64 |  | censored_bridge.foldnorm_loglikelihood |
| scifort_censored_bridge | censored_foldnorm_nnlf |  |  | scifort_foldnorm_censored_nnlf_f64 |  | censored_bridge.foldnorm_nnlf |
| scifort_censored_bridge | censored_gamma_loglikelihood |  |  | scifort_gamma_censored_loglikelihood_f64 |  | censored_bridge.gamma_loglikelihood |
| scifort_censored_bridge | censored_gamma_nnlf |  |  | scifort_gamma_censored_nnlf_f64 |  | censored_bridge.gamma_nnlf |
| scifort_censored_bridge | censored_gausshyper_loglikelihood |  |  | scifort_gausshyper_censored_loglikelihood_f64 |  | censored_bridge.gausshyper_loglikelihood |
| scifort_censored_bridge | censored_gausshyper_nnlf |  |  | scifort_gausshyper_censored_nnlf_f64 |  | censored_bridge.gausshyper_nnlf |
| scifort_censored_bridge | censored_genexpon_loglikelihood |  |  | scifort_genexpon_censored_loglikelihood_f64 |  | censored_bridge.genexpon_loglikelihood |
| scifort_censored_bridge | censored_genexpon_nnlf |  |  | scifort_genexpon_censored_nnlf_f64 |  | censored_bridge.genexpon_nnlf |
| scifort_censored_bridge | censored_genextreme_loglikelihood |  |  | scifort_genextreme_censored_loglikelihood_f64 |  | censored_bridge.genextreme_loglikelihood |
| scifort_censored_bridge | censored_genextreme_nnlf |  |  | scifort_genextreme_censored_nnlf_f64 |  | censored_bridge.genextreme_nnlf |
| scifort_censored_bridge | censored_gengamma_loglikelihood |  |  | scifort_gengamma_censored_loglikelihood_f64 |  | censored_bridge.gengamma_loglikelihood |
| scifort_censored_bridge | censored_gengamma_nnlf |  |  | scifort_gengamma_censored_nnlf_f64 |  | censored_bridge.gengamma_nnlf |
| scifort_censored_bridge | censored_genhalflogistic_loglikelihood |  |  | scifort_genhalflogistic_censored_loglikelihood_f64 |  | censored_bridge.genhalflogistic_loglikelihood |
| scifort_censored_bridge | censored_genhalflogistic_nnlf |  |  | scifort_genhalflogistic_censored_nnlf_f64 |  | censored_bridge.genhalflogistic_nnlf |
| scifort_censored_bridge | censored_genhyperbolic_loglikelihood |  |  | scifort_genhyperbolic_censored_loglikelihood_f64 |  | censored_bridge.genhyperbolic_loglikelihood |
| scifort_censored_bridge | censored_genhyperbolic_nnlf |  |  | scifort_genhyperbolic_censored_nnlf_f64 |  | censored_bridge.genhyperbolic_nnlf |
| scifort_censored_bridge | censored_geninvgauss_loglikelihood |  |  | scifort_geninvgauss_censored_loglikelihood_f64 |  | censored_bridge.geninvgauss_loglikelihood |
| scifort_censored_bridge | censored_geninvgauss_nnlf |  |  | scifort_geninvgauss_censored_nnlf_f64 |  | censored_bridge.geninvgauss_nnlf |
| scifort_censored_bridge | censored_genlogistic_loglikelihood |  |  | scifort_genlogistic_censored_loglikelihood_f64 |  | censored_bridge.genlogistic_loglikelihood |
| scifort_censored_bridge | censored_genlogistic_nnlf |  |  | scifort_genlogistic_censored_nnlf_f64 |  | censored_bridge.genlogistic_nnlf |
| scifort_censored_bridge | censored_gennorm_loglikelihood |  |  | scifort_gennorm_censored_loglikelihood_f64 |  | censored_bridge.gennorm_loglikelihood |
| scifort_censored_bridge | censored_gennorm_nnlf |  |  | scifort_gennorm_censored_nnlf_f64 |  | censored_bridge.gennorm_nnlf |
| scifort_censored_bridge | censored_genpareto_loglikelihood |  |  | scifort_genpareto_censored_loglikelihood_f64 |  | censored_bridge.genpareto_loglikelihood |
| scifort_censored_bridge | censored_genpareto_nnlf |  |  | scifort_genpareto_censored_nnlf_f64 |  | censored_bridge.genpareto_nnlf |
| scifort_censored_bridge | censored_gibrat_loglikelihood |  |  | scifort_gibrat_censored_loglikelihood_f64 |  | censored_bridge.gibrat_loglikelihood |
| scifort_censored_bridge | censored_gibrat_nnlf |  |  | scifort_gibrat_censored_nnlf_f64 |  | censored_bridge.gibrat_nnlf |
| scifort_censored_bridge | censored_gompertz_loglikelihood |  |  | scifort_gompertz_censored_loglikelihood_f64 |  | censored_bridge.gompertz_loglikelihood |
| scifort_censored_bridge | censored_gompertz_nnlf |  |  | scifort_gompertz_censored_nnlf_f64 |  | censored_bridge.gompertz_nnlf |
| scifort_censored_bridge | censored_gumbel_l_loglikelihood |  |  | scifort_gumbel_l_censored_loglikelihood_f64 |  | censored_bridge.gumbel_l_loglikelihood |
| scifort_censored_bridge | censored_gumbel_l_nnlf |  |  | scifort_gumbel_l_censored_nnlf_f64 |  | censored_bridge.gumbel_l_nnlf |
| scifort_censored_bridge | censored_gumbel_r_loglikelihood |  |  | scifort_gumbel_r_censored_loglikelihood_f64 |  | censored_bridge.gumbel_r_loglikelihood |
| scifort_censored_bridge | censored_gumbel_r_nnlf |  |  | scifort_gumbel_r_censored_nnlf_f64 |  | censored_bridge.gumbel_r_nnlf |
| scifort_censored_bridge | censored_halfcauchy_loglikelihood |  |  | scifort_halfcauchy_censored_loglikelihood_f64 |  | censored_bridge.halfcauchy_loglikelihood |
| scifort_censored_bridge | censored_halfcauchy_nnlf |  |  | scifort_halfcauchy_censored_nnlf_f64 |  | censored_bridge.halfcauchy_nnlf |
| scifort_censored_bridge | censored_halfgennorm_loglikelihood |  |  | scifort_halfgennorm_censored_loglikelihood_f64 |  | censored_bridge.halfgennorm_loglikelihood |
| scifort_censored_bridge | censored_halfgennorm_nnlf |  |  | scifort_halfgennorm_censored_nnlf_f64 |  | censored_bridge.halfgennorm_nnlf |
| scifort_censored_bridge | censored_halflogistic_loglikelihood |  |  | scifort_halflogistic_censored_loglikelihood_f64 |  | censored_bridge.halflogistic_loglikelihood |
| scifort_censored_bridge | censored_halflogistic_nnlf |  |  | scifort_halflogistic_censored_nnlf_f64 |  | censored_bridge.halflogistic_nnlf |
| scifort_censored_bridge | censored_halfnorm_loglikelihood |  |  | scifort_halfnorm_censored_loglikelihood_f64 |  | censored_bridge.halfnorm_loglikelihood |
| scifort_censored_bridge | censored_halfnorm_nnlf |  |  | scifort_halfnorm_censored_nnlf_f64 |  | censored_bridge.halfnorm_nnlf |
| scifort_censored_bridge | censored_hypsecant_loglikelihood |  |  | scifort_hypsecant_censored_loglikelihood_f64 |  | censored_bridge.hypsecant_loglikelihood |
| scifort_censored_bridge | censored_hypsecant_nnlf |  |  | scifort_hypsecant_censored_nnlf_f64 |  | censored_bridge.hypsecant_nnlf |
| scifort_censored_bridge | censored_invgamma_loglikelihood |  |  | scifort_invgamma_censored_loglikelihood_f64 |  | censored_bridge.invgamma_loglikelihood |
| scifort_censored_bridge | censored_invgamma_nnlf |  |  | scifort_invgamma_censored_nnlf_f64 |  | censored_bridge.invgamma_nnlf |
| scifort_censored_bridge | censored_invgauss_loglikelihood |  |  | scifort_invgauss_censored_loglikelihood_f64 |  | censored_bridge.invgauss_loglikelihood |
| scifort_censored_bridge | censored_invgauss_nnlf |  |  | scifort_invgauss_censored_nnlf_f64 |  | censored_bridge.invgauss_nnlf |
| scifort_censored_bridge | censored_invweibull_loglikelihood |  |  | scifort_invweibull_censored_loglikelihood_f64 |  | censored_bridge.invweibull_loglikelihood |
| scifort_censored_bridge | censored_invweibull_nnlf |  |  | scifort_invweibull_censored_nnlf_f64 |  | censored_bridge.invweibull_nnlf |
| scifort_censored_bridge | censored_irwinhall_loglikelihood |  |  | scifort_irwinhall_censored_loglikelihood_f64 |  | censored_bridge.irwinhall_loglikelihood |
| scifort_censored_bridge | censored_irwinhall_nnlf |  |  | scifort_irwinhall_censored_nnlf_f64 |  | censored_bridge.irwinhall_nnlf |
| scifort_censored_bridge | censored_jf_skew_t_loglikelihood |  |  | scifort_jf_skew_t_censored_loglikelihood_f64 |  | censored_bridge.jf_skew_t_loglikelihood |
| scifort_censored_bridge | censored_jf_skew_t_nnlf |  |  | scifort_jf_skew_t_censored_nnlf_f64 |  | censored_bridge.jf_skew_t_nnlf |
| scifort_censored_bridge | censored_johnsonsb_loglikelihood |  |  | scifort_johnsonsb_censored_loglikelihood_f64 |  | censored_bridge.johnsonsb_loglikelihood |
| scifort_censored_bridge | censored_johnsonsb_nnlf |  |  | scifort_johnsonsb_censored_nnlf_f64 |  | censored_bridge.johnsonsb_nnlf |
| scifort_censored_bridge | censored_johnsonsu_loglikelihood |  |  | scifort_johnsonsu_censored_loglikelihood_f64 |  | censored_bridge.johnsonsu_loglikelihood |
| scifort_censored_bridge | censored_johnsonsu_nnlf |  |  | scifort_johnsonsu_censored_nnlf_f64 |  | censored_bridge.johnsonsu_nnlf |
| scifort_censored_bridge | censored_kappa3_loglikelihood |  |  | scifort_kappa3_censored_loglikelihood_f64 |  | censored_bridge.kappa3_loglikelihood |
| scifort_censored_bridge | censored_kappa3_nnlf |  |  | scifort_kappa3_censored_nnlf_f64 |  | censored_bridge.kappa3_nnlf |
| scifort_censored_bridge | censored_kappa4_loglikelihood |  |  | scifort_kappa4_censored_loglikelihood_f64 |  | censored_bridge.kappa4_loglikelihood |
| scifort_censored_bridge | censored_kappa4_nnlf |  |  | scifort_kappa4_censored_nnlf_f64 |  | censored_bridge.kappa4_nnlf |
| scifort_censored_bridge | censored_ksone_loglikelihood |  |  | scifort_ksone_censored_loglikelihood_f64 |  | censored_bridge.ksone_loglikelihood |
| scifort_censored_bridge | censored_ksone_nnlf |  |  | scifort_ksone_censored_nnlf_f64 |  | censored_bridge.ksone_nnlf |
| scifort_censored_bridge | censored_kstwo_loglikelihood |  |  | scifort_kstwo_censored_loglikelihood_f64 |  | censored_bridge.kstwo_loglikelihood |
| scifort_censored_bridge | censored_kstwo_nnlf |  |  | scifort_kstwo_censored_nnlf_f64 |  | censored_bridge.kstwo_nnlf |
| scifort_censored_bridge | censored_kstwobign_loglikelihood |  |  | scifort_kstwobign_censored_loglikelihood_f64 |  | censored_bridge.kstwobign_loglikelihood |
| scifort_censored_bridge | censored_kstwobign_nnlf |  |  | scifort_kstwobign_censored_nnlf_f64 |  | censored_bridge.kstwobign_nnlf |
| scifort_censored_bridge | censored_landau_loglikelihood |  |  | scifort_landau_censored_loglikelihood_f64 |  | censored_bridge.landau_loglikelihood |
| scifort_censored_bridge | censored_landau_nnlf |  |  | scifort_landau_censored_nnlf_f64 |  | censored_bridge.landau_nnlf |
| scifort_censored_bridge | censored_laplace_asymmetric_loglikelihood |  |  | scifort_laplace_asymmetric_censored_loglikelihood_f64 |  | censored_bridge.laplace_asymmetric_loglikelihood |
| scifort_censored_bridge | censored_laplace_asymmetric_nnlf |  |  | scifort_laplace_asymmetric_censored_nnlf_f64 |  | censored_bridge.laplace_asymmetric_nnlf |
| scifort_censored_bridge | censored_laplace_loglikelihood |  |  | scifort_laplace_censored_loglikelihood_f64 |  | censored_bridge.laplace_loglikelihood |
| scifort_censored_bridge | censored_laplace_nnlf |  |  | scifort_laplace_censored_nnlf_f64 |  | censored_bridge.laplace_nnlf |
| scifort_censored_bridge | censored_levy_l_loglikelihood |  |  | scifort_levy_l_censored_loglikelihood_f64 |  | censored_bridge.levy_l_loglikelihood |
| scifort_censored_bridge | censored_levy_l_nnlf |  |  | scifort_levy_l_censored_nnlf_f64 |  | censored_bridge.levy_l_nnlf |
| scifort_censored_bridge | censored_levy_loglikelihood |  |  | scifort_levy_censored_loglikelihood_f64 |  | censored_bridge.levy_loglikelihood |
| scifort_censored_bridge | censored_levy_nnlf |  |  | scifort_levy_censored_nnlf_f64 |  | censored_bridge.levy_nnlf |
| scifort_censored_bridge | censored_levy_stable_loglikelihood |  |  | scifort_levy_stable_censored_loglikelihood_f64 |  | censored_bridge.levy_stable_loglikelihood |
| scifort_censored_bridge | censored_levy_stable_nnlf |  |  | scifort_levy_stable_censored_nnlf_f64 |  | censored_bridge.levy_stable_nnlf |
| scifort_censored_bridge | censored_loggamma_loglikelihood |  |  | scifort_loggamma_censored_loglikelihood_f64 |  | censored_bridge.loggamma_loglikelihood |
| scifort_censored_bridge | censored_loggamma_nnlf |  |  | scifort_loggamma_censored_nnlf_f64 |  | censored_bridge.loggamma_nnlf |
| scifort_censored_bridge | censored_logistic_loglikelihood |  |  | scifort_logistic_censored_loglikelihood_f64 |  | censored_bridge.logistic_loglikelihood |
| scifort_censored_bridge | censored_logistic_nnlf |  |  | scifort_logistic_censored_nnlf_f64 |  | censored_bridge.logistic_nnlf |
| scifort_censored_bridge | censored_loglaplace_loglikelihood |  |  | scifort_loglaplace_censored_loglikelihood_f64 |  | censored_bridge.loglaplace_loglikelihood |
| scifort_censored_bridge | censored_loglaplace_nnlf |  |  | scifort_loglaplace_censored_nnlf_f64 |  | censored_bridge.loglaplace_nnlf |
| scifort_censored_bridge | censored_lognormal_loglikelihood |  |  | scifort_lognormal_censored_loglikelihood_f64 |  | censored_bridge.lognormal_loglikelihood |
| scifort_censored_bridge | censored_lognormal_nnlf |  |  | scifort_lognormal_censored_nnlf_f64 |  | censored_bridge.lognormal_nnlf |
| scifort_censored_bridge | censored_loguniform_loglikelihood |  |  | scifort_loguniform_censored_loglikelihood_f64 |  | censored_bridge.loguniform_loglikelihood |
| scifort_censored_bridge | censored_loguniform_nnlf |  |  | scifort_loguniform_censored_nnlf_f64 |  | censored_bridge.loguniform_nnlf |
| scifort_censored_bridge | censored_lomax_loglikelihood |  |  | scifort_lomax_censored_loglikelihood_f64 |  | censored_bridge.lomax_loglikelihood |
| scifort_censored_bridge | censored_lomax_nnlf |  |  | scifort_lomax_censored_nnlf_f64 |  | censored_bridge.lomax_nnlf |
| scifort_censored_bridge | censored_maxwell_loglikelihood |  |  | scifort_maxwell_censored_loglikelihood_f64 |  | censored_bridge.maxwell_loglikelihood |
| scifort_censored_bridge | censored_maxwell_nnlf |  |  | scifort_maxwell_censored_nnlf_f64 |  | censored_bridge.maxwell_nnlf |
| scifort_censored_bridge | censored_mielke_loglikelihood |  |  | scifort_mielke_censored_loglikelihood_f64 |  | censored_bridge.mielke_loglikelihood |
| scifort_censored_bridge | censored_mielke_nnlf |  |  | scifort_mielke_censored_nnlf_f64 |  | censored_bridge.mielke_nnlf |
| scifort_censored_bridge | censored_moyal_loglikelihood |  |  | scifort_moyal_censored_loglikelihood_f64 |  | censored_bridge.moyal_loglikelihood |
| scifort_censored_bridge | censored_moyal_nnlf |  |  | scifort_moyal_censored_nnlf_f64 |  | censored_bridge.moyal_nnlf |
| scifort_censored_bridge | censored_nakagami_loglikelihood |  |  | scifort_nakagami_censored_loglikelihood_f64 |  | censored_bridge.nakagami_loglikelihood |
| scifort_censored_bridge | censored_nakagami_nnlf |  |  | scifort_nakagami_censored_nnlf_f64 |  | censored_bridge.nakagami_nnlf |
| scifort_censored_bridge | censored_ncf_loglikelihood |  |  | scifort_ncf_censored_loglikelihood_f64 |  | censored_bridge.ncf_loglikelihood |
| scifort_censored_bridge | censored_ncf_nnlf |  |  | scifort_ncf_censored_nnlf_f64 |  | censored_bridge.ncf_nnlf |
| scifort_censored_bridge | censored_nct_loglikelihood |  |  | scifort_nct_censored_loglikelihood_f64 |  | censored_bridge.nct_loglikelihood |
| scifort_censored_bridge | censored_nct_nnlf |  |  | scifort_nct_censored_nnlf_f64 |  | censored_bridge.nct_nnlf |
| scifort_censored_bridge | censored_ncx2_loglikelihood |  |  | scifort_ncx2_censored_loglikelihood_f64 |  | censored_bridge.ncx2_loglikelihood |
| scifort_censored_bridge | censored_ncx2_nnlf |  |  | scifort_ncx2_censored_nnlf_f64 |  | censored_bridge.ncx2_nnlf |
| scifort_censored_bridge | censored_normal_loglikelihood |  |  | scifort_normal_censored_loglikelihood_f64 |  | censored_bridge.normal_loglikelihood |
| scifort_censored_bridge | censored_normal_nnlf |  |  | scifort_normal_censored_nnlf_f64 |  | censored_bridge.normal_nnlf |
| scifort_censored_bridge | censored_norminvgauss_loglikelihood |  |  | scifort_norminvgauss_censored_loglikelihood_f64 |  | censored_bridge.norminvgauss_loglikelihood |
| scifort_censored_bridge | censored_norminvgauss_nnlf |  |  | scifort_norminvgauss_censored_nnlf_f64 |  | censored_bridge.norminvgauss_nnlf |
| scifort_censored_bridge | censored_pareto_loglikelihood |  |  | scifort_pareto_censored_loglikelihood_f64 |  | censored_bridge.pareto_loglikelihood |
| scifort_censored_bridge | censored_pareto_nnlf |  |  | scifort_pareto_censored_nnlf_f64 |  | censored_bridge.pareto_nnlf |
| scifort_censored_bridge | censored_pearson3_loglikelihood |  |  | scifort_pearson3_censored_loglikelihood_f64 |  | censored_bridge.pearson3_loglikelihood |
| scifort_censored_bridge | censored_pearson3_nnlf |  |  | scifort_pearson3_censored_nnlf_f64 |  | censored_bridge.pearson3_nnlf |
| scifort_censored_bridge | censored_powerlaw_loglikelihood |  |  | scifort_powerlaw_censored_loglikelihood_f64 |  | censored_bridge.powerlaw_loglikelihood |
| scifort_censored_bridge | censored_powerlaw_nnlf |  |  | scifort_powerlaw_censored_nnlf_f64 |  | censored_bridge.powerlaw_nnlf |
| scifort_censored_bridge | censored_powerlognorm_loglikelihood |  |  | scifort_powerlognorm_censored_loglikelihood_f64 |  | censored_bridge.powerlognorm_loglikelihood |
| scifort_censored_bridge | censored_powerlognorm_nnlf |  |  | scifort_powerlognorm_censored_nnlf_f64 |  | censored_bridge.powerlognorm_nnlf |
| scifort_censored_bridge | censored_powernorm_loglikelihood |  |  | scifort_powernorm_censored_loglikelihood_f64 |  | censored_bridge.powernorm_loglikelihood |
| scifort_censored_bridge | censored_powernorm_nnlf |  |  | scifort_powernorm_censored_nnlf_f64 |  | censored_bridge.powernorm_nnlf |
| scifort_censored_bridge | censored_rayleigh_loglikelihood |  |  | scifort_rayleigh_censored_loglikelihood_f64 |  | censored_bridge.rayleigh_loglikelihood |
| scifort_censored_bridge | censored_rayleigh_nnlf |  |  | scifort_rayleigh_censored_nnlf_f64 |  | censored_bridge.rayleigh_nnlf |
| scifort_censored_bridge | censored_rdist_loglikelihood |  |  | scifort_rdist_censored_loglikelihood_f64 |  | censored_bridge.rdist_loglikelihood |
| scifort_censored_bridge | censored_rdist_nnlf |  |  | scifort_rdist_censored_nnlf_f64 |  | censored_bridge.rdist_nnlf |
| scifort_censored_bridge | censored_recipinvgauss_loglikelihood |  |  | scifort_recipinvgauss_censored_loglikelihood_f64 |  | censored_bridge.recipinvgauss_loglikelihood |
| scifort_censored_bridge | censored_recipinvgauss_nnlf |  |  | scifort_recipinvgauss_censored_nnlf_f64 |  | censored_bridge.recipinvgauss_nnlf |
| scifort_censored_bridge | censored_rel_breitwigner_loglikelihood |  |  | scifort_rel_breitwigner_censored_loglikelihood_f64 |  | censored_bridge.rel_breitwigner_loglikelihood |
| scifort_censored_bridge | censored_rel_breitwigner_nnlf |  |  | scifort_rel_breitwigner_censored_nnlf_f64 |  | censored_bridge.rel_breitwigner_nnlf |
| scifort_censored_bridge | censored_rice_loglikelihood |  |  | scifort_rice_censored_loglikelihood_f64 |  | censored_bridge.rice_loglikelihood |
| scifort_censored_bridge | censored_rice_nnlf |  |  | scifort_rice_censored_nnlf_f64 |  | censored_bridge.rice_nnlf |
| scifort_censored_bridge | censored_semicircular_loglikelihood |  |  | scifort_semicircular_censored_loglikelihood_f64 |  | censored_bridge.semicircular_loglikelihood |
| scifort_censored_bridge | censored_semicircular_nnlf |  |  | scifort_semicircular_censored_nnlf_f64 |  | censored_bridge.semicircular_nnlf |
| scifort_censored_bridge | censored_skewcauchy_loglikelihood |  |  | scifort_skewcauchy_censored_loglikelihood_f64 |  | censored_bridge.skewcauchy_loglikelihood |
| scifort_censored_bridge | censored_skewcauchy_nnlf |  |  | scifort_skewcauchy_censored_nnlf_f64 |  | censored_bridge.skewcauchy_nnlf |
| scifort_censored_bridge | censored_skewnorm_loglikelihood |  |  | scifort_skewnorm_censored_loglikelihood_f64 |  | censored_bridge.skewnorm_loglikelihood |
| scifort_censored_bridge | censored_skewnorm_nnlf |  |  | scifort_skewnorm_censored_nnlf_f64 |  | censored_bridge.skewnorm_nnlf |
| scifort_censored_bridge | censored_studentized_range_loglikelihood |  |  | scifort_studentized_range_censored_loglikelihood_f64 |  | censored_bridge.studentized_range_loglikelihood |
| scifort_censored_bridge | censored_studentized_range_nnlf |  |  | scifort_studentized_range_censored_nnlf_f64 |  | censored_bridge.studentized_range_nnlf |
| scifort_censored_bridge | censored_t_loglikelihood |  |  | scifort_t_censored_loglikelihood_f64 |  | censored_bridge.t_loglikelihood |
| scifort_censored_bridge | censored_t_nnlf |  |  | scifort_t_censored_nnlf_f64 |  | censored_bridge.t_nnlf |
| scifort_censored_bridge | censored_trapezoid_loglikelihood |  |  | scifort_trapezoid_censored_loglikelihood_f64 |  | censored_bridge.trapezoid_loglikelihood |
| scifort_censored_bridge | censored_trapezoid_nnlf |  |  | scifort_trapezoid_censored_nnlf_f64 |  | censored_bridge.trapezoid_nnlf |
| scifort_censored_bridge | censored_triang_loglikelihood |  |  | scifort_triang_censored_loglikelihood_f64 |  | censored_bridge.triang_loglikelihood |
| scifort_censored_bridge | censored_triang_nnlf |  |  | scifort_triang_censored_nnlf_f64 |  | censored_bridge.triang_nnlf |
| scifort_censored_bridge | censored_truncexpon_loglikelihood |  |  | scifort_truncexpon_censored_loglikelihood_f64 |  | censored_bridge.truncexpon_loglikelihood |
| scifort_censored_bridge | censored_truncexpon_nnlf |  |  | scifort_truncexpon_censored_nnlf_f64 |  | censored_bridge.truncexpon_nnlf |
| scifort_censored_bridge | censored_truncnorm_loglikelihood |  |  | scifort_truncnorm_censored_loglikelihood_f64 |  | censored_bridge.truncnorm_loglikelihood |
| scifort_censored_bridge | censored_truncnorm_nnlf |  |  | scifort_truncnorm_censored_nnlf_f64 |  | censored_bridge.truncnorm_nnlf |
| scifort_censored_bridge | censored_truncpareto_loglikelihood |  |  | scifort_truncpareto_censored_loglikelihood_f64 |  | censored_bridge.truncpareto_loglikelihood |
| scifort_censored_bridge | censored_truncpareto_nnlf |  |  | scifort_truncpareto_censored_nnlf_f64 |  | censored_bridge.truncpareto_nnlf |
| scifort_censored_bridge | censored_truncweibull_min_loglikelihood |  |  | scifort_truncweibull_min_censored_loglikelihood_f64 |  | censored_bridge.truncweibull_min_loglikelihood |
| scifort_censored_bridge | censored_truncweibull_min_nnlf |  |  | scifort_truncweibull_min_censored_nnlf_f64 |  | censored_bridge.truncweibull_min_nnlf |
| scifort_censored_bridge | censored_tukeylambda_loglikelihood |  |  | scifort_tukeylambda_censored_loglikelihood_f64 |  | censored_bridge.tukeylambda_loglikelihood |
| scifort_censored_bridge | censored_tukeylambda_nnlf |  |  | scifort_tukeylambda_censored_nnlf_f64 |  | censored_bridge.tukeylambda_nnlf |
| scifort_censored_bridge | censored_uniform_loglikelihood |  |  | scifort_uniform_censored_loglikelihood_f64 |  | censored_bridge.uniform_loglikelihood |
| scifort_censored_bridge | censored_uniform_nnlf |  |  | scifort_uniform_censored_nnlf_f64 |  | censored_bridge.uniform_nnlf |
| scifort_censored_bridge | censored_vonmises_line_loglikelihood |  |  | scifort_vonmises_line_censored_loglikelihood_f64 |  | censored_bridge.vonmises_line_loglikelihood |
| scifort_censored_bridge | censored_vonmises_line_nnlf |  |  | scifort_vonmises_line_censored_nnlf_f64 |  | censored_bridge.vonmises_line_nnlf |
| scifort_censored_bridge | censored_vonmises_loglikelihood |  |  | scifort_vonmises_censored_loglikelihood_f64 |  | censored_bridge.vonmises_loglikelihood |
| scifort_censored_bridge | censored_vonmises_nnlf |  |  | scifort_vonmises_censored_nnlf_f64 |  | censored_bridge.vonmises_nnlf |
| scifort_censored_bridge | censored_wald_loglikelihood |  |  | scifort_wald_censored_loglikelihood_f64 |  | censored_bridge.wald_loglikelihood |
| scifort_censored_bridge | censored_wald_nnlf |  |  | scifort_wald_censored_nnlf_f64 |  | censored_bridge.wald_nnlf |
| scifort_censored_bridge | censored_weibull_loglikelihood |  |  | scifort_weibull_censored_loglikelihood_f64 |  | censored_bridge.weibull_loglikelihood |
| scifort_censored_bridge | censored_weibull_max_loglikelihood |  |  | scifort_weibull_max_censored_loglikelihood_f64 |  | censored_bridge.weibull_max_loglikelihood |
| scifort_censored_bridge | censored_weibull_max_nnlf |  |  | scifort_weibull_max_censored_nnlf_f64 |  | censored_bridge.weibull_max_nnlf |
| scifort_censored_bridge | censored_weibull_nnlf |  |  | scifort_weibull_censored_nnlf_f64 |  | censored_bridge.weibull_nnlf |
| scifort_censored_bridge | censored_wrapcauchy_loglikelihood |  |  | scifort_wrapcauchy_censored_loglikelihood_f64 |  | censored_bridge.wrapcauchy_loglikelihood |
| scifort_censored_bridge | censored_wrapcauchy_nnlf |  |  | scifort_wrapcauchy_censored_nnlf_f64 |  | censored_bridge.wrapcauchy_nnlf |
| scifort_censored_nd_bridge | censored_nd_alpha_loglikelihood |  |  | scifort_alpha_censored_loglikelihood_reduce_f64 |  | censored_nd.alpha_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_alpha_nnlf |  |  | scifort_alpha_censored_nnlf_reduce_f64 |  | censored_nd.alpha_nnlf |
| scifort_censored_nd_bridge | censored_nd_anglit_loglikelihood |  |  | scifort_anglit_censored_loglikelihood_reduce_f64 |  | censored_nd.anglit_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_anglit_nnlf |  |  | scifort_anglit_censored_nnlf_reduce_f64 |  | censored_nd.anglit_nnlf |
| scifort_censored_nd_bridge | censored_nd_arcsine_loglikelihood |  |  | scifort_arcsine_censored_loglikelihood_reduce_f64 |  | censored_nd.arcsine_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_arcsine_nnlf |  |  | scifort_arcsine_censored_nnlf_reduce_f64 |  | censored_nd.arcsine_nnlf |
| scifort_censored_nd_bridge | censored_nd_argus_loglikelihood |  |  | scifort_argus_censored_loglikelihood_reduce_f64 |  | censored_nd.argus_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_argus_nnlf |  |  | scifort_argus_censored_nnlf_reduce_f64 |  | censored_nd.argus_nnlf |
| scifort_censored_nd_bridge | censored_nd_beta_loglikelihood |  |  | scifort_beta_censored_loglikelihood_reduce_f64 |  | censored_nd.beta_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_beta_nnlf |  |  | scifort_beta_censored_nnlf_reduce_f64 |  | censored_nd.beta_nnlf |
| scifort_censored_nd_bridge | censored_nd_betaprime_loglikelihood |  |  | scifort_betaprime_censored_loglikelihood_reduce_f64 |  | censored_nd.betaprime_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_betaprime_nnlf |  |  | scifort_betaprime_censored_nnlf_reduce_f64 |  | censored_nd.betaprime_nnlf |
| scifort_censored_nd_bridge | censored_nd_bradford_loglikelihood |  |  | scifort_bradford_censored_loglikelihood_reduce_f64 |  | censored_nd.bradford_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_bradford_nnlf |  |  | scifort_bradford_censored_nnlf_reduce_f64 |  | censored_nd.bradford_nnlf |
| scifort_censored_nd_bridge | censored_nd_burr12_loglikelihood |  |  | scifort_burr12_censored_loglikelihood_reduce_f64 |  | censored_nd.burr12_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_burr12_nnlf |  |  | scifort_burr12_censored_nnlf_reduce_f64 |  | censored_nd.burr12_nnlf |
| scifort_censored_nd_bridge | censored_nd_burr_loglikelihood |  |  | scifort_burr_censored_loglikelihood_reduce_f64 |  | censored_nd.burr_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_burr_nnlf |  |  | scifort_burr_censored_nnlf_reduce_f64 |  | censored_nd.burr_nnlf |
| scifort_censored_nd_bridge | censored_nd_cauchy_loglikelihood |  |  | scifort_cauchy_censored_loglikelihood_reduce_f64 |  | censored_nd.cauchy_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_cauchy_nnlf |  |  | scifort_cauchy_censored_nnlf_reduce_f64 |  | censored_nd.cauchy_nnlf |
| scifort_censored_nd_bridge | censored_nd_chi2_loglikelihood |  |  | scifort_chi2_censored_loglikelihood_reduce_f64 |  | censored_nd.chi2_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_chi2_nnlf |  |  | scifort_chi2_censored_nnlf_reduce_f64 |  | censored_nd.chi2_nnlf |
| scifort_censored_nd_bridge | censored_nd_chi_loglikelihood |  |  | scifort_chi_censored_loglikelihood_reduce_f64 |  | censored_nd.chi_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_chi_nnlf |  |  | scifort_chi_censored_nnlf_reduce_f64 |  | censored_nd.chi_nnlf |
| scifort_censored_nd_bridge | censored_nd_cosine_loglikelihood |  |  | scifort_cosine_censored_loglikelihood_reduce_f64 |  | censored_nd.cosine_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_cosine_nnlf |  |  | scifort_cosine_censored_nnlf_reduce_f64 |  | censored_nd.cosine_nnlf |
| scifort_censored_nd_bridge | censored_nd_crystalball_loglikelihood |  |  | scifort_crystalball_censored_loglikelihood_reduce_f64 |  | censored_nd.crystalball_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_crystalball_nnlf |  |  | scifort_crystalball_censored_nnlf_reduce_f64 |  | censored_nd.crystalball_nnlf |
| scifort_censored_nd_bridge | censored_nd_dgamma_loglikelihood |  |  | scifort_dgamma_censored_loglikelihood_reduce_f64 |  | censored_nd.dgamma_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_dgamma_nnlf |  |  | scifort_dgamma_censored_nnlf_reduce_f64 |  | censored_nd.dgamma_nnlf |
| scifort_censored_nd_bridge | censored_nd_dpareto_lognorm_loglikelihood |  |  | scifort_dpareto_lognorm_censored_loglikelihood_reduce_f64 |  | censored_nd.dpareto_lognorm_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_dpareto_lognorm_nnlf |  |  | scifort_dpareto_lognorm_censored_nnlf_reduce_f64 |  | censored_nd.dpareto_lognorm_nnlf |
| scifort_censored_nd_bridge | censored_nd_dweibull_loglikelihood |  |  | scifort_dweibull_censored_loglikelihood_reduce_f64 |  | censored_nd.dweibull_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_dweibull_nnlf |  |  | scifort_dweibull_censored_nnlf_reduce_f64 |  | censored_nd.dweibull_nnlf |
| scifort_censored_nd_bridge | censored_nd_erlang_loglikelihood |  |  | scifort_erlang_censored_loglikelihood_reduce_f64 |  | censored_nd.erlang_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_erlang_nnlf |  |  | scifort_erlang_censored_nnlf_reduce_f64 |  | censored_nd.erlang_nnlf |
| scifort_censored_nd_bridge | censored_nd_exponential_loglikelihood |  |  | scifort_exponential_censored_loglikelihood_reduce_f64 |  | censored_nd.exponential_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_exponential_nnlf |  |  | scifort_exponential_censored_nnlf_reduce_f64 |  | censored_nd.exponential_nnlf |
| scifort_censored_nd_bridge | censored_nd_exponnorm_loglikelihood |  |  | scifort_exponnorm_censored_loglikelihood_reduce_f64 |  | censored_nd.exponnorm_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_exponnorm_nnlf |  |  | scifort_exponnorm_censored_nnlf_reduce_f64 |  | censored_nd.exponnorm_nnlf |
| scifort_censored_nd_bridge | censored_nd_exponpow_loglikelihood |  |  | scifort_exponpow_censored_loglikelihood_reduce_f64 |  | censored_nd.exponpow_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_exponpow_nnlf |  |  | scifort_exponpow_censored_nnlf_reduce_f64 |  | censored_nd.exponpow_nnlf |
| scifort_censored_nd_bridge | censored_nd_exponweib_loglikelihood |  |  | scifort_exponweib_censored_loglikelihood_reduce_f64 |  | censored_nd.exponweib_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_exponweib_nnlf |  |  | scifort_exponweib_censored_nnlf_reduce_f64 |  | censored_nd.exponweib_nnlf |
| scifort_censored_nd_bridge | censored_nd_f_loglikelihood |  |  | scifort_f_censored_loglikelihood_reduce_f64 |  | censored_nd.f_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_f_nnlf |  |  | scifort_f_censored_nnlf_reduce_f64 |  | censored_nd.f_nnlf |
| scifort_censored_nd_bridge | censored_nd_fatiguelife_loglikelihood |  |  | scifort_fatiguelife_censored_loglikelihood_reduce_f64 |  | censored_nd.fatiguelife_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_fatiguelife_nnlf |  |  | scifort_fatiguelife_censored_nnlf_reduce_f64 |  | censored_nd.fatiguelife_nnlf |
| scifort_censored_nd_bridge | censored_nd_fisk_loglikelihood |  |  | scifort_fisk_censored_loglikelihood_reduce_f64 |  | censored_nd.fisk_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_fisk_nnlf |  |  | scifort_fisk_censored_nnlf_reduce_f64 |  | censored_nd.fisk_nnlf |
| scifort_censored_nd_bridge | censored_nd_foldcauchy_loglikelihood |  |  | scifort_foldcauchy_censored_loglikelihood_reduce_f64 |  | censored_nd.foldcauchy_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_foldcauchy_nnlf |  |  | scifort_foldcauchy_censored_nnlf_reduce_f64 |  | censored_nd.foldcauchy_nnlf |
| scifort_censored_nd_bridge | censored_nd_foldnorm_loglikelihood |  |  | scifort_foldnorm_censored_loglikelihood_reduce_f64 |  | censored_nd.foldnorm_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_foldnorm_nnlf |  |  | scifort_foldnorm_censored_nnlf_reduce_f64 |  | censored_nd.foldnorm_nnlf |
| scifort_censored_nd_bridge | censored_nd_gamma_loglikelihood |  |  | scifort_gamma_censored_loglikelihood_reduce_f64 |  | censored_nd.gamma_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_gamma_nnlf |  |  | scifort_gamma_censored_nnlf_reduce_f64 |  | censored_nd.gamma_nnlf |
| scifort_censored_nd_bridge | censored_nd_gausshyper_loglikelihood |  |  | scifort_gausshyper_censored_loglikelihood_reduce_f64 |  | censored_nd.gausshyper_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_gausshyper_nnlf |  |  | scifort_gausshyper_censored_nnlf_reduce_f64 |  | censored_nd.gausshyper_nnlf |
| scifort_censored_nd_bridge | censored_nd_genexpon_loglikelihood |  |  | scifort_genexpon_censored_loglikelihood_reduce_f64 |  | censored_nd.genexpon_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_genexpon_nnlf |  |  | scifort_genexpon_censored_nnlf_reduce_f64 |  | censored_nd.genexpon_nnlf |
| scifort_censored_nd_bridge | censored_nd_genextreme_loglikelihood |  |  | scifort_genextreme_censored_loglikelihood_reduce_f64 |  | censored_nd.genextreme_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_genextreme_nnlf |  |  | scifort_genextreme_censored_nnlf_reduce_f64 |  | censored_nd.genextreme_nnlf |
| scifort_censored_nd_bridge | censored_nd_gengamma_loglikelihood |  |  | scifort_gengamma_censored_loglikelihood_reduce_f64 |  | censored_nd.gengamma_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_gengamma_nnlf |  |  | scifort_gengamma_censored_nnlf_reduce_f64 |  | censored_nd.gengamma_nnlf |
| scifort_censored_nd_bridge | censored_nd_genhalflogistic_loglikelihood |  |  | scifort_genhalflogistic_censored_loglikelihood_reduce_f64 |  | censored_nd.genhalflogistic_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_genhalflogistic_nnlf |  |  | scifort_genhalflogistic_censored_nnlf_reduce_f64 |  | censored_nd.genhalflogistic_nnlf |
| scifort_censored_nd_bridge | censored_nd_genhyperbolic_loglikelihood |  |  | scifort_genhyperbolic_censored_loglikelihood_reduce_f64 |  | censored_nd.genhyperbolic_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_genhyperbolic_nnlf |  |  | scifort_genhyperbolic_censored_nnlf_reduce_f64 |  | censored_nd.genhyperbolic_nnlf |
| scifort_censored_nd_bridge | censored_nd_geninvgauss_loglikelihood |  |  | scifort_geninvgauss_censored_loglikelihood_reduce_f64 |  | censored_nd.geninvgauss_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_geninvgauss_nnlf |  |  | scifort_geninvgauss_censored_nnlf_reduce_f64 |  | censored_nd.geninvgauss_nnlf |
| scifort_censored_nd_bridge | censored_nd_genlogistic_loglikelihood |  |  | scifort_genlogistic_censored_loglikelihood_reduce_f64 |  | censored_nd.genlogistic_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_genlogistic_nnlf |  |  | scifort_genlogistic_censored_nnlf_reduce_f64 |  | censored_nd.genlogistic_nnlf |
| scifort_censored_nd_bridge | censored_nd_gennorm_loglikelihood |  |  | scifort_gennorm_censored_loglikelihood_reduce_f64 |  | censored_nd.gennorm_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_gennorm_nnlf |  |  | scifort_gennorm_censored_nnlf_reduce_f64 |  | censored_nd.gennorm_nnlf |
| scifort_censored_nd_bridge | censored_nd_genpareto_loglikelihood |  |  | scifort_genpareto_censored_loglikelihood_reduce_f64 |  | censored_nd.genpareto_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_genpareto_nnlf |  |  | scifort_genpareto_censored_nnlf_reduce_f64 |  | censored_nd.genpareto_nnlf |
| scifort_censored_nd_bridge | censored_nd_gibrat_loglikelihood |  |  | scifort_gibrat_censored_loglikelihood_reduce_f64 |  | censored_nd.gibrat_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_gibrat_nnlf |  |  | scifort_gibrat_censored_nnlf_reduce_f64 |  | censored_nd.gibrat_nnlf |
| scifort_censored_nd_bridge | censored_nd_gompertz_loglikelihood |  |  | scifort_gompertz_censored_loglikelihood_reduce_f64 |  | censored_nd.gompertz_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_gompertz_nnlf |  |  | scifort_gompertz_censored_nnlf_reduce_f64 |  | censored_nd.gompertz_nnlf |
| scifort_censored_nd_bridge | censored_nd_gumbel_l_loglikelihood |  |  | scifort_gumbel_l_censored_loglikelihood_reduce_f64 |  | censored_nd.gumbel_l_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_gumbel_l_nnlf |  |  | scifort_gumbel_l_censored_nnlf_reduce_f64 |  | censored_nd.gumbel_l_nnlf |
| scifort_censored_nd_bridge | censored_nd_gumbel_r_loglikelihood |  |  | scifort_gumbel_r_censored_loglikelihood_reduce_f64 |  | censored_nd.gumbel_r_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_gumbel_r_nnlf |  |  | scifort_gumbel_r_censored_nnlf_reduce_f64 |  | censored_nd.gumbel_r_nnlf |
| scifort_censored_nd_bridge | censored_nd_halfcauchy_loglikelihood |  |  | scifort_halfcauchy_censored_loglikelihood_reduce_f64 |  | censored_nd.halfcauchy_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_halfcauchy_nnlf |  |  | scifort_halfcauchy_censored_nnlf_reduce_f64 |  | censored_nd.halfcauchy_nnlf |
| scifort_censored_nd_bridge | censored_nd_halfgennorm_loglikelihood |  |  | scifort_halfgennorm_censored_loglikelihood_reduce_f64 |  | censored_nd.halfgennorm_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_halfgennorm_nnlf |  |  | scifort_halfgennorm_censored_nnlf_reduce_f64 |  | censored_nd.halfgennorm_nnlf |
| scifort_censored_nd_bridge | censored_nd_halflogistic_loglikelihood |  |  | scifort_halflogistic_censored_loglikelihood_reduce_f64 |  | censored_nd.halflogistic_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_halflogistic_nnlf |  |  | scifort_halflogistic_censored_nnlf_reduce_f64 |  | censored_nd.halflogistic_nnlf |
| scifort_censored_nd_bridge | censored_nd_halfnorm_loglikelihood |  |  | scifort_halfnorm_censored_loglikelihood_reduce_f64 |  | censored_nd.halfnorm_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_halfnorm_nnlf |  |  | scifort_halfnorm_censored_nnlf_reduce_f64 |  | censored_nd.halfnorm_nnlf |
| scifort_censored_nd_bridge | censored_nd_hypsecant_loglikelihood |  |  | scifort_hypsecant_censored_loglikelihood_reduce_f64 |  | censored_nd.hypsecant_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_hypsecant_nnlf |  |  | scifort_hypsecant_censored_nnlf_reduce_f64 |  | censored_nd.hypsecant_nnlf |
| scifort_censored_nd_bridge | censored_nd_invgamma_loglikelihood |  |  | scifort_invgamma_censored_loglikelihood_reduce_f64 |  | censored_nd.invgamma_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_invgamma_nnlf |  |  | scifort_invgamma_censored_nnlf_reduce_f64 |  | censored_nd.invgamma_nnlf |
| scifort_censored_nd_bridge | censored_nd_invgauss_loglikelihood |  |  | scifort_invgauss_censored_loglikelihood_reduce_f64 |  | censored_nd.invgauss_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_invgauss_nnlf |  |  | scifort_invgauss_censored_nnlf_reduce_f64 |  | censored_nd.invgauss_nnlf |
| scifort_censored_nd_bridge | censored_nd_invweibull_loglikelihood |  |  | scifort_invweibull_censored_loglikelihood_reduce_f64 |  | censored_nd.invweibull_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_invweibull_nnlf |  |  | scifort_invweibull_censored_nnlf_reduce_f64 |  | censored_nd.invweibull_nnlf |
| scifort_censored_nd_bridge | censored_nd_irwinhall_loglikelihood |  |  | scifort_irwinhall_censored_loglikelihood_reduce_f64 |  | censored_nd.irwinhall_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_irwinhall_nnlf |  |  | scifort_irwinhall_censored_nnlf_reduce_f64 |  | censored_nd.irwinhall_nnlf |
| scifort_censored_nd_bridge | censored_nd_jf_skew_t_loglikelihood |  |  | scifort_jf_skew_t_censored_loglikelihood_reduce_f64 |  | censored_nd.jf_skew_t_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_jf_skew_t_nnlf |  |  | scifort_jf_skew_t_censored_nnlf_reduce_f64 |  | censored_nd.jf_skew_t_nnlf |
| scifort_censored_nd_bridge | censored_nd_johnsonsb_loglikelihood |  |  | scifort_johnsonsb_censored_loglikelihood_reduce_f64 |  | censored_nd.johnsonsb_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_johnsonsb_nnlf |  |  | scifort_johnsonsb_censored_nnlf_reduce_f64 |  | censored_nd.johnsonsb_nnlf |
| scifort_censored_nd_bridge | censored_nd_johnsonsu_loglikelihood |  |  | scifort_johnsonsu_censored_loglikelihood_reduce_f64 |  | censored_nd.johnsonsu_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_johnsonsu_nnlf |  |  | scifort_johnsonsu_censored_nnlf_reduce_f64 |  | censored_nd.johnsonsu_nnlf |
| scifort_censored_nd_bridge | censored_nd_kappa3_loglikelihood |  |  | scifort_kappa3_censored_loglikelihood_reduce_f64 |  | censored_nd.kappa3_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_kappa3_nnlf |  |  | scifort_kappa3_censored_nnlf_reduce_f64 |  | censored_nd.kappa3_nnlf |
| scifort_censored_nd_bridge | censored_nd_kappa4_loglikelihood |  |  | scifort_kappa4_censored_loglikelihood_reduce_f64 |  | censored_nd.kappa4_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_kappa4_nnlf |  |  | scifort_kappa4_censored_nnlf_reduce_f64 |  | censored_nd.kappa4_nnlf |
| scifort_censored_nd_bridge | censored_nd_ksone_loglikelihood |  |  | scifort_ksone_censored_loglikelihood_reduce_f64 |  | censored_nd.ksone_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_ksone_nnlf |  |  | scifort_ksone_censored_nnlf_reduce_f64 |  | censored_nd.ksone_nnlf |
| scifort_censored_nd_bridge | censored_nd_kstwo_loglikelihood |  |  | scifort_kstwo_censored_loglikelihood_reduce_f64 |  | censored_nd.kstwo_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_kstwo_nnlf |  |  | scifort_kstwo_censored_nnlf_reduce_f64 |  | censored_nd.kstwo_nnlf |
| scifort_censored_nd_bridge | censored_nd_kstwobign_loglikelihood |  |  | scifort_kstwobign_censored_loglikelihood_reduce_f64 |  | censored_nd.kstwobign_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_kstwobign_nnlf |  |  | scifort_kstwobign_censored_nnlf_reduce_f64 |  | censored_nd.kstwobign_nnlf |
| scifort_censored_nd_bridge | censored_nd_landau_loglikelihood |  |  | scifort_landau_censored_loglikelihood_reduce_f64 |  | censored_nd.landau_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_landau_nnlf |  |  | scifort_landau_censored_nnlf_reduce_f64 |  | censored_nd.landau_nnlf |
| scifort_censored_nd_bridge | censored_nd_laplace_asymmetric_loglikelihood |  |  | scifort_laplace_asymmetric_censored_loglikelihood_reduce_f64 |  | censored_nd.laplace_asymmetric_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_laplace_asymmetric_nnlf |  |  | scifort_laplace_asymmetric_censored_nnlf_reduce_f64 |  | censored_nd.laplace_asymmetric_nnlf |
| scifort_censored_nd_bridge | censored_nd_laplace_loglikelihood |  |  | scifort_laplace_censored_loglikelihood_reduce_f64 |  | censored_nd.laplace_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_laplace_nnlf |  |  | scifort_laplace_censored_nnlf_reduce_f64 |  | censored_nd.laplace_nnlf |
| scifort_censored_nd_bridge | censored_nd_levy_l_loglikelihood |  |  | scifort_levy_l_censored_loglikelihood_reduce_f64 |  | censored_nd.levy_l_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_levy_l_nnlf |  |  | scifort_levy_l_censored_nnlf_reduce_f64 |  | censored_nd.levy_l_nnlf |
| scifort_censored_nd_bridge | censored_nd_levy_loglikelihood |  |  | scifort_levy_censored_loglikelihood_reduce_f64 |  | censored_nd.levy_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_levy_nnlf |  |  | scifort_levy_censored_nnlf_reduce_f64 |  | censored_nd.levy_nnlf |
| scifort_censored_nd_bridge | censored_nd_levy_stable_loglikelihood |  |  | scifort_levy_stable_censored_loglikelihood_reduce_f64 |  | censored_nd.levy_stable_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_levy_stable_nnlf |  |  | scifort_levy_stable_censored_nnlf_reduce_f64 |  | censored_nd.levy_stable_nnlf |
| scifort_censored_nd_bridge | censored_nd_loggamma_loglikelihood |  |  | scifort_loggamma_censored_loglikelihood_reduce_f64 |  | censored_nd.loggamma_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_loggamma_nnlf |  |  | scifort_loggamma_censored_nnlf_reduce_f64 |  | censored_nd.loggamma_nnlf |
| scifort_censored_nd_bridge | censored_nd_logistic_loglikelihood |  |  | scifort_logistic_censored_loglikelihood_reduce_f64 |  | censored_nd.logistic_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_logistic_nnlf |  |  | scifort_logistic_censored_nnlf_reduce_f64 |  | censored_nd.logistic_nnlf |
| scifort_censored_nd_bridge | censored_nd_loglaplace_loglikelihood |  |  | scifort_loglaplace_censored_loglikelihood_reduce_f64 |  | censored_nd.loglaplace_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_loglaplace_nnlf |  |  | scifort_loglaplace_censored_nnlf_reduce_f64 |  | censored_nd.loglaplace_nnlf |
| scifort_censored_nd_bridge | censored_nd_lognormal_loglikelihood |  |  | scifort_lognormal_censored_loglikelihood_reduce_f64 |  | censored_nd.lognormal_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_lognormal_nnlf |  |  | scifort_lognormal_censored_nnlf_reduce_f64 |  | censored_nd.lognormal_nnlf |
| scifort_censored_nd_bridge | censored_nd_loguniform_loglikelihood |  |  | scifort_loguniform_censored_loglikelihood_reduce_f64 |  | censored_nd.loguniform_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_loguniform_nnlf |  |  | scifort_loguniform_censored_nnlf_reduce_f64 |  | censored_nd.loguniform_nnlf |
| scifort_censored_nd_bridge | censored_nd_lomax_loglikelihood |  |  | scifort_lomax_censored_loglikelihood_reduce_f64 |  | censored_nd.lomax_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_lomax_nnlf |  |  | scifort_lomax_censored_nnlf_reduce_f64 |  | censored_nd.lomax_nnlf |
| scifort_censored_nd_bridge | censored_nd_maxwell_loglikelihood |  |  | scifort_maxwell_censored_loglikelihood_reduce_f64 |  | censored_nd.maxwell_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_maxwell_nnlf |  |  | scifort_maxwell_censored_nnlf_reduce_f64 |  | censored_nd.maxwell_nnlf |
| scifort_censored_nd_bridge | censored_nd_mielke_loglikelihood |  |  | scifort_mielke_censored_loglikelihood_reduce_f64 |  | censored_nd.mielke_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_mielke_nnlf |  |  | scifort_mielke_censored_nnlf_reduce_f64 |  | censored_nd.mielke_nnlf |
| scifort_censored_nd_bridge | censored_nd_moyal_loglikelihood |  |  | scifort_moyal_censored_loglikelihood_reduce_f64 |  | censored_nd.moyal_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_moyal_nnlf |  |  | scifort_moyal_censored_nnlf_reduce_f64 |  | censored_nd.moyal_nnlf |
| scifort_censored_nd_bridge | censored_nd_nakagami_loglikelihood |  |  | scifort_nakagami_censored_loglikelihood_reduce_f64 |  | censored_nd.nakagami_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_nakagami_nnlf |  |  | scifort_nakagami_censored_nnlf_reduce_f64 |  | censored_nd.nakagami_nnlf |
| scifort_censored_nd_bridge | censored_nd_ncf_loglikelihood |  |  | scifort_ncf_censored_loglikelihood_reduce_f64 |  | censored_nd.ncf_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_ncf_nnlf |  |  | scifort_ncf_censored_nnlf_reduce_f64 |  | censored_nd.ncf_nnlf |
| scifort_censored_nd_bridge | censored_nd_nct_loglikelihood |  |  | scifort_nct_censored_loglikelihood_reduce_f64 |  | censored_nd.nct_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_nct_nnlf |  |  | scifort_nct_censored_nnlf_reduce_f64 |  | censored_nd.nct_nnlf |
| scifort_censored_nd_bridge | censored_nd_ncx2_loglikelihood |  |  | scifort_ncx2_censored_loglikelihood_reduce_f64 |  | censored_nd.ncx2_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_ncx2_nnlf |  |  | scifort_ncx2_censored_nnlf_reduce_f64 |  | censored_nd.ncx2_nnlf |
| scifort_censored_nd_bridge | censored_nd_normal_loglikelihood |  |  | scifort_normal_censored_loglikelihood_reduce_f64 |  | censored_nd.normal_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_normal_nnlf |  |  | scifort_normal_censored_nnlf_reduce_f64 |  | censored_nd.normal_nnlf |
| scifort_censored_nd_bridge | censored_nd_norminvgauss_loglikelihood |  |  | scifort_norminvgauss_censored_loglikelihood_reduce_f64 |  | censored_nd.norminvgauss_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_norminvgauss_nnlf |  |  | scifort_norminvgauss_censored_nnlf_reduce_f64 |  | censored_nd.norminvgauss_nnlf |
| scifort_censored_nd_bridge | censored_nd_pareto_loglikelihood |  |  | scifort_pareto_censored_loglikelihood_reduce_f64 |  | censored_nd.pareto_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_pareto_nnlf |  |  | scifort_pareto_censored_nnlf_reduce_f64 |  | censored_nd.pareto_nnlf |
| scifort_censored_nd_bridge | censored_nd_pearson3_loglikelihood |  |  | scifort_pearson3_censored_loglikelihood_reduce_f64 |  | censored_nd.pearson3_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_pearson3_nnlf |  |  | scifort_pearson3_censored_nnlf_reduce_f64 |  | censored_nd.pearson3_nnlf |
| scifort_censored_nd_bridge | censored_nd_powerlaw_loglikelihood |  |  | scifort_powerlaw_censored_loglikelihood_reduce_f64 |  | censored_nd.powerlaw_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_powerlaw_nnlf |  |  | scifort_powerlaw_censored_nnlf_reduce_f64 |  | censored_nd.powerlaw_nnlf |
| scifort_censored_nd_bridge | censored_nd_powerlognorm_loglikelihood |  |  | scifort_powerlognorm_censored_loglikelihood_reduce_f64 |  | censored_nd.powerlognorm_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_powerlognorm_nnlf |  |  | scifort_powerlognorm_censored_nnlf_reduce_f64 |  | censored_nd.powerlognorm_nnlf |
| scifort_censored_nd_bridge | censored_nd_powernorm_loglikelihood |  |  | scifort_powernorm_censored_loglikelihood_reduce_f64 |  | censored_nd.powernorm_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_powernorm_nnlf |  |  | scifort_powernorm_censored_nnlf_reduce_f64 |  | censored_nd.powernorm_nnlf |
| scifort_censored_nd_bridge | censored_nd_rayleigh_loglikelihood |  |  | scifort_rayleigh_censored_loglikelihood_reduce_f64 |  | censored_nd.rayleigh_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_rayleigh_nnlf |  |  | scifort_rayleigh_censored_nnlf_reduce_f64 |  | censored_nd.rayleigh_nnlf |
| scifort_censored_nd_bridge | censored_nd_rdist_loglikelihood |  |  | scifort_rdist_censored_loglikelihood_reduce_f64 |  | censored_nd.rdist_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_rdist_nnlf |  |  | scifort_rdist_censored_nnlf_reduce_f64 |  | censored_nd.rdist_nnlf |
| scifort_censored_nd_bridge | censored_nd_recipinvgauss_loglikelihood |  |  | scifort_recipinvgauss_censored_loglikelihood_reduce_f64 |  | censored_nd.recipinvgauss_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_recipinvgauss_nnlf |  |  | scifort_recipinvgauss_censored_nnlf_reduce_f64 |  | censored_nd.recipinvgauss_nnlf |
| scifort_censored_nd_bridge | censored_nd_rel_breitwigner_loglikelihood |  |  | scifort_rel_breitwigner_censored_loglikelihood_reduce_f64 |  | censored_nd.rel_breitwigner_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_rel_breitwigner_nnlf |  |  | scifort_rel_breitwigner_censored_nnlf_reduce_f64 |  | censored_nd.rel_breitwigner_nnlf |
| scifort_censored_nd_bridge | censored_nd_rice_loglikelihood |  |  | scifort_rice_censored_loglikelihood_reduce_f64 |  | censored_nd.rice_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_rice_nnlf |  |  | scifort_rice_censored_nnlf_reduce_f64 |  | censored_nd.rice_nnlf |
| scifort_censored_nd_bridge | censored_nd_semicircular_loglikelihood |  |  | scifort_semicircular_censored_loglikelihood_reduce_f64 |  | censored_nd.semicircular_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_semicircular_nnlf |  |  | scifort_semicircular_censored_nnlf_reduce_f64 |  | censored_nd.semicircular_nnlf |
| scifort_censored_nd_bridge | censored_nd_skewcauchy_loglikelihood |  |  | scifort_skewcauchy_censored_loglikelihood_reduce_f64 |  | censored_nd.skewcauchy_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_skewcauchy_nnlf |  |  | scifort_skewcauchy_censored_nnlf_reduce_f64 |  | censored_nd.skewcauchy_nnlf |
| scifort_censored_nd_bridge | censored_nd_skewnorm_loglikelihood |  |  | scifort_skewnorm_censored_loglikelihood_reduce_f64 |  | censored_nd.skewnorm_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_skewnorm_nnlf |  |  | scifort_skewnorm_censored_nnlf_reduce_f64 |  | censored_nd.skewnorm_nnlf |
| scifort_censored_nd_bridge | censored_nd_studentized_range_loglikelihood |  |  | scifort_studentized_range_censored_loglikelihood_reduce_f64 |  | censored_nd.studentized_range_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_studentized_range_nnlf |  |  | scifort_studentized_range_censored_nnlf_reduce_f64 |  | censored_nd.studentized_range_nnlf |
| scifort_censored_nd_bridge | censored_nd_t_loglikelihood |  |  | scifort_t_censored_loglikelihood_reduce_f64 |  | censored_nd.t_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_t_nnlf |  |  | scifort_t_censored_nnlf_reduce_f64 |  | censored_nd.t_nnlf |
| scifort_censored_nd_bridge | censored_nd_trapezoid_loglikelihood |  |  | scifort_trapezoid_censored_loglikelihood_reduce_f64 |  | censored_nd.trapezoid_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_trapezoid_nnlf |  |  | scifort_trapezoid_censored_nnlf_reduce_f64 |  | censored_nd.trapezoid_nnlf |
| scifort_censored_nd_bridge | censored_nd_triang_loglikelihood |  |  | scifort_triang_censored_loglikelihood_reduce_f64 |  | censored_nd.triang_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_triang_nnlf |  |  | scifort_triang_censored_nnlf_reduce_f64 |  | censored_nd.triang_nnlf |
| scifort_censored_nd_bridge | censored_nd_truncexpon_loglikelihood |  |  | scifort_truncexpon_censored_loglikelihood_reduce_f64 |  | censored_nd.truncexpon_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_truncexpon_nnlf |  |  | scifort_truncexpon_censored_nnlf_reduce_f64 |  | censored_nd.truncexpon_nnlf |
| scifort_censored_nd_bridge | censored_nd_truncnorm_loglikelihood |  |  | scifort_truncnorm_censored_loglikelihood_reduce_f64 |  | censored_nd.truncnorm_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_truncnorm_nnlf |  |  | scifort_truncnorm_censored_nnlf_reduce_f64 |  | censored_nd.truncnorm_nnlf |
| scifort_censored_nd_bridge | censored_nd_truncpareto_loglikelihood |  |  | scifort_truncpareto_censored_loglikelihood_reduce_f64 |  | censored_nd.truncpareto_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_truncpareto_nnlf |  |  | scifort_truncpareto_censored_nnlf_reduce_f64 |  | censored_nd.truncpareto_nnlf |
| scifort_censored_nd_bridge | censored_nd_truncweibull_min_loglikelihood |  |  | scifort_truncweibull_min_censored_loglikelihood_reduce_f64 |  | censored_nd.truncweibull_min_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_truncweibull_min_nnlf |  |  | scifort_truncweibull_min_censored_nnlf_reduce_f64 |  | censored_nd.truncweibull_min_nnlf |
| scifort_censored_nd_bridge | censored_nd_tukeylambda_loglikelihood |  |  | scifort_tukeylambda_censored_loglikelihood_reduce_f64 |  | censored_nd.tukeylambda_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_tukeylambda_nnlf |  |  | scifort_tukeylambda_censored_nnlf_reduce_f64 |  | censored_nd.tukeylambda_nnlf |
| scifort_censored_nd_bridge | censored_nd_uniform_loglikelihood |  |  | scifort_uniform_censored_loglikelihood_reduce_f64 |  | censored_nd.uniform_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_uniform_nnlf |  |  | scifort_uniform_censored_nnlf_reduce_f64 |  | censored_nd.uniform_nnlf |
| scifort_censored_nd_bridge | censored_nd_vonmises_line_loglikelihood |  |  | scifort_vonmises_line_censored_loglikelihood_reduce_f64 |  | censored_nd.vonmises_line_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_vonmises_line_nnlf |  |  | scifort_vonmises_line_censored_nnlf_reduce_f64 |  | censored_nd.vonmises_line_nnlf |
| scifort_censored_nd_bridge | censored_nd_vonmises_loglikelihood |  |  | scifort_vonmises_censored_loglikelihood_reduce_f64 |  | censored_nd.vonmises_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_vonmises_nnlf |  |  | scifort_vonmises_censored_nnlf_reduce_f64 |  | censored_nd.vonmises_nnlf |
| scifort_censored_nd_bridge | censored_nd_wald_loglikelihood |  |  | scifort_wald_censored_loglikelihood_reduce_f64 |  | censored_nd.wald_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_wald_nnlf |  |  | scifort_wald_censored_nnlf_reduce_f64 |  | censored_nd.wald_nnlf |
| scifort_censored_nd_bridge | censored_nd_weibull_loglikelihood |  |  | scifort_weibull_censored_loglikelihood_reduce_f64 |  | censored_nd.weibull_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_weibull_max_loglikelihood |  |  | scifort_weibull_max_censored_loglikelihood_reduce_f64 |  | censored_nd.weibull_max_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_weibull_max_nnlf |  |  | scifort_weibull_max_censored_nnlf_reduce_f64 |  | censored_nd.weibull_max_nnlf |
| scifort_censored_nd_bridge | censored_nd_weibull_nnlf |  |  | scifort_weibull_censored_nnlf_reduce_f64 |  | censored_nd.weibull_nnlf |
| scifort_censored_nd_bridge | censored_nd_wrapcauchy_loglikelihood |  |  | scifort_wrapcauchy_censored_loglikelihood_reduce_f64 |  | censored_nd.wrapcauchy_loglikelihood |
| scifort_censored_nd_bridge | censored_nd_wrapcauchy_nnlf |  |  | scifort_wrapcauchy_censored_nnlf_reduce_f64 |  | censored_nd.wrapcauchy_nnlf |
| scifort_chi2 | chi2_cdf | scifort_chi2_cdf_f64 | scifort_chi2_cdf_vec_f64 |  | scifort_chi2_cdf_elementwise_f64 | chi2.cdf |
| scifort_chi2 | chi2_isf | scifort_chi2_isf_f64 | scifort_chi2_isf_vec_f64 |  | scifort_chi2_isf_elementwise_f64 | chi2.isf |
| scifort_chi2 | chi2_logcdf | scifort_chi2_logcdf_f64 | scifort_chi2_logcdf_vec_f64 |  | scifort_chi2_logcdf_elementwise_f64 | chi2.logcdf |
| scifort_chi2 | chi2_logpdf | scifort_chi2_logpdf_f64 | scifort_chi2_logpdf_vec_f64 |  | scifort_chi2_logpdf_elementwise_f64 | chi2.logpdf |
| scifort_chi2 | chi2_logsf | scifort_chi2_logsf_f64 | scifort_chi2_logsf_vec_f64 |  | scifort_chi2_logsf_elementwise_f64 | chi2.logsf |
| scifort_chi2 | chi2_pdf | scifort_chi2_pdf_f64 | scifort_chi2_pdf_vec_f64 |  | scifort_chi2_pdf_elementwise_f64 | chi2.pdf |
| scifort_chi2 | chi2_ppf | scifort_chi2_ppf_f64 | scifort_chi2_ppf_vec_f64 |  | scifort_chi2_ppf_elementwise_f64 | chi2.ppf |
| scifort_chi2 | chi2_sf | scifort_chi2_sf_f64 | scifort_chi2_sf_vec_f64 |  | scifort_chi2_sf_elementwise_f64 | chi2.sf |
| scifort_chi_probability_bridge | chi_cdf | scifort_chi_cdf_f64 | scifort_chi_cdf_vec_f64 |  | scifort_chi_cdf_elementwise_f64 | chi.cdf |
| scifort_chi_probability_bridge | chi_isf | scifort_chi_isf_f64 | scifort_chi_isf_vec_f64 |  | scifort_chi_isf_elementwise_f64 | chi.isf |
| scifort_chi_probability_bridge | chi_logcdf | scifort_chi_logcdf_f64 | scifort_chi_logcdf_vec_f64 |  | scifort_chi_logcdf_elementwise_f64 | chi.logcdf |
| scifort_chi_probability_bridge | chi_logpdf | scifort_chi_logpdf_f64 | scifort_chi_logpdf_vec_f64 |  | scifort_chi_logpdf_elementwise_f64 | chi.logpdf |
| scifort_chi_probability_bridge | chi_logsf | scifort_chi_logsf_f64 | scifort_chi_logsf_vec_f64 |  | scifort_chi_logsf_elementwise_f64 | chi.logsf |
| scifort_chi_probability_bridge | chi_pdf | scifort_chi_pdf_f64 | scifort_chi_pdf_vec_f64 |  | scifort_chi_pdf_elementwise_f64 | chi.pdf |
| scifort_chi_probability_bridge | chi_ppf | scifort_chi_ppf_f64 | scifort_chi_ppf_vec_f64 |  | scifort_chi_ppf_elementwise_f64 | chi.ppf |
| scifort_chi_probability_bridge | chi_sf | scifort_chi_sf_f64 | scifort_chi_sf_vec_f64 |  | scifort_chi_sf_elementwise_f64 | chi.sf |
| scifort_cluster_hierarchy_bridge | average_condensed |  |  | scifort_cluster_hierarchy_average_condensed |  | cluster_hierarchy.average_condensed |
| scifort_cluster_hierarchy_bridge | average_observations |  |  | scifort_cluster_hierarchy_average_observations |  | cluster_hierarchy.average_observations |
| scifort_cluster_hierarchy_bridge | centroid_condensed |  |  | scifort_cluster_hierarchy_centroid_condensed |  | cluster_hierarchy.centroid_condensed |
| scifort_cluster_hierarchy_bridge | centroid_observations |  |  | scifort_cluster_hierarchy_centroid_observations |  | cluster_hierarchy.centroid_observations |
| scifort_cluster_hierarchy_bridge | complete_condensed |  |  | scifort_cluster_hierarchy_complete_condensed |  | cluster_hierarchy.complete_condensed |
| scifort_cluster_hierarchy_bridge | complete_observations |  |  | scifort_cluster_hierarchy_complete_observations |  | cluster_hierarchy.complete_observations |
| scifort_cluster_hierarchy_bridge | cophenetic_correlation |  |  | scifort_cluster_hierarchy_cophenetic_correlation |  | cluster_hierarchy.cophenetic_correlation |
| scifort_cluster_hierarchy_bridge | cophenetic_distances |  |  | scifort_cluster_hierarchy_cophenetic_distances |  | cluster_hierarchy.cophenetic_distances |
| scifort_cluster_hierarchy_bridge | correspond |  |  | scifort_cluster_hierarchy_correspond |  | cluster_hierarchy.correspond |
| scifort_cluster_hierarchy_bridge | cut_tree |  |  | scifort_cluster_hierarchy_cut_tree |  | cluster_hierarchy.cut_tree |
| scifort_cluster_hierarchy_bridge | dendrogram |  |  | scifort_cluster_hierarchy_dendrogram |  | cluster_hierarchy.dendrogram |
| scifort_cluster_hierarchy_bridge | fcluster_distance |  |  | scifort_cluster_hierarchy_fcluster_distance |  | cluster_hierarchy.fcluster_distance |
| scifort_cluster_hierarchy_bridge | fcluster_inconsistent |  |  | scifort_cluster_hierarchy_fcluster_inconsistent |  | cluster_hierarchy.fcluster_inconsistent |
| scifort_cluster_hierarchy_bridge | fcluster_integer |  |  | scifort_cluster_hierarchy_fcluster_integer |  | cluster_hierarchy.fcluster_integer |
| scifort_cluster_hierarchy_bridge | fcluster_maxclust |  |  | scifort_cluster_hierarchy_fcluster_maxclust |  | cluster_hierarchy.fcluster_maxclust |
| scifort_cluster_hierarchy_bridge | fcluster_maxclust_monocrit |  |  | scifort_cluster_hierarchy_fcluster_maxclust_monocrit |  | cluster_hierarchy.fcluster_maxclust_monocrit |
| scifort_cluster_hierarchy_bridge | fcluster_monocrit |  |  | scifort_cluster_hierarchy_fcluster_monocrit |  | cluster_hierarchy.fcluster_monocrit |
| scifort_cluster_hierarchy_bridge | fcluster_real |  |  | scifort_cluster_hierarchy_fcluster_real |  | cluster_hierarchy.fcluster_real |
| scifort_cluster_hierarchy_bridge | fclusterdata_integer |  |  | scifort_cluster_hierarchy_fclusterdata_integer |  | cluster_hierarchy.fclusterdata_integer |
| scifort_cluster_hierarchy_bridge | fclusterdata_real |  |  | scifort_cluster_hierarchy_fclusterdata_real |  | cluster_hierarchy.fclusterdata_real |
| scifort_cluster_hierarchy_bridge | from_mlab_linkage |  |  | scifort_cluster_hierarchy_from_mlab_linkage |  | cluster_hierarchy.from_mlab_linkage |
| scifort_cluster_hierarchy_bridge | inconsistent |  |  | scifort_cluster_hierarchy_inconsistent |  | cluster_hierarchy.inconsistent |
| scifort_cluster_hierarchy_bridge | is_isomorphic |  |  | scifort_cluster_hierarchy_is_isomorphic |  | cluster_hierarchy.is_isomorphic |
| scifort_cluster_hierarchy_bridge | is_monotonic |  |  | scifort_cluster_hierarchy_is_monotonic |  | cluster_hierarchy.is_monotonic |
| scifort_cluster_hierarchy_bridge | is_valid_im |  |  | scifort_cluster_hierarchy_is_valid_im |  | cluster_hierarchy.is_valid_im |
| scifort_cluster_hierarchy_bridge | is_valid_linkage |  |  | scifort_cluster_hierarchy_is_valid_linkage |  | cluster_hierarchy.is_valid_linkage |
| scifort_cluster_hierarchy_bridge | leaders |  |  | scifort_cluster_hierarchy_leaders |  | cluster_hierarchy.leaders |
| scifort_cluster_hierarchy_bridge | leaves_list |  |  | scifort_cluster_hierarchy_leaves_list |  | cluster_hierarchy.leaves_list |
| scifort_cluster_hierarchy_bridge | linkage_condensed |  |  | scifort_cluster_hierarchy_linkage_condensed |  | cluster_hierarchy.linkage_condensed |
| scifort_cluster_hierarchy_bridge | linkage_observations |  |  | scifort_cluster_hierarchy_linkage_observations |  | cluster_hierarchy.linkage_observations |
| scifort_cluster_hierarchy_bridge | maxdists |  |  | scifort_cluster_hierarchy_maxdists |  | cluster_hierarchy.maxdists |
| scifort_cluster_hierarchy_bridge | maxinconsts |  |  | scifort_cluster_hierarchy_maxinconsts |  | cluster_hierarchy.maxinconsts |
| scifort_cluster_hierarchy_bridge | maxrstat |  |  | scifort_cluster_hierarchy_maxrstat |  | cluster_hierarchy.maxrstat |
| scifort_cluster_hierarchy_bridge | median_condensed |  |  | scifort_cluster_hierarchy_median_condensed |  | cluster_hierarchy.median_condensed |
| scifort_cluster_hierarchy_bridge | median_observations |  |  | scifort_cluster_hierarchy_median_observations |  | cluster_hierarchy.median_observations |
| scifort_cluster_hierarchy_bridge | num_obs_linkage |  |  | scifort_cluster_hierarchy_num_obs_linkage |  | cluster_hierarchy.num_obs_linkage |
| scifort_cluster_hierarchy_bridge | optimal_leaf_ordering_condensed |  |  | scifort_cluster_hierarchy_optimal_leaf_ordering_condensed |  | cluster_hierarchy.optimal_leaf_ordering_condensed |
| scifort_cluster_hierarchy_bridge | optimal_leaf_ordering_observations |  |  | scifort_cluster_hierarchy_optimal_leaf_ordering_observations |  | cluster_hierarchy.optimal_leaf_ordering_observations |
| scifort_cluster_hierarchy_bridge | single_condensed |  |  | scifort_cluster_hierarchy_single_condensed |  | cluster_hierarchy.single_condensed |
| scifort_cluster_hierarchy_bridge | single_observations |  |  | scifort_cluster_hierarchy_single_observations |  | cluster_hierarchy.single_observations |
| scifort_cluster_hierarchy_bridge | to_mlab_linkage |  |  | scifort_cluster_hierarchy_to_mlab_linkage |  | cluster_hierarchy.to_mlab_linkage |
| scifort_cluster_hierarchy_bridge | to_tree |  |  | scifort_cluster_hierarchy_to_tree |  | cluster_hierarchy.to_tree |
| scifort_cluster_hierarchy_bridge | ward_condensed |  |  | scifort_cluster_hierarchy_ward_condensed |  | cluster_hierarchy.ward_condensed |
| scifort_cluster_hierarchy_bridge | ward_observations |  |  | scifort_cluster_hierarchy_ward_observations |  | cluster_hierarchy.ward_observations |
| scifort_cluster_hierarchy_bridge | weighted_condensed |  |  | scifort_cluster_hierarchy_weighted_condensed |  | cluster_hierarchy.weighted_condensed |
| scifort_cluster_hierarchy_bridge | weighted_observations |  |  | scifort_cluster_hierarchy_weighted_observations |  | cluster_hierarchy.weighted_observations |
| scifort_cluster_vq_bridge | kmeans2_count |  |  | scifort_cluster_vq_kmeans2_count |  | cluster_vq.kmeans2_count |
| scifort_cluster_vq_bridge | kmeans2_matrix |  |  | scifort_cluster_vq_kmeans2_matrix |  | cluster_vq.kmeans2_matrix |
| scifort_cluster_vq_bridge | kmeans2_vector_count |  |  | scifort_cluster_vq_kmeans2_vector_count |  | cluster_vq.kmeans2_vector_count |
| scifort_cluster_vq_bridge | kmeans2_vector_initial |  |  | scifort_cluster_vq_kmeans2_vector_initial |  | cluster_vq.kmeans2_vector_initial |
| scifort_cluster_vq_bridge | kmeans_count |  |  | scifort_cluster_vq_kmeans_count |  | cluster_vq.kmeans_count |
| scifort_cluster_vq_bridge | kmeans_matrix |  |  | scifort_cluster_vq_kmeans_matrix |  | cluster_vq.kmeans_matrix |
| scifort_cluster_vq_bridge | kmeans_vector_count |  |  | scifort_cluster_vq_kmeans_vector_count |  | cluster_vq.kmeans_vector_count |
| scifort_cluster_vq_bridge | kmeans_vector_initial |  |  | scifort_cluster_vq_kmeans_vector_initial |  | cluster_vq.kmeans_vector_initial |
| scifort_cluster_vq_bridge | vq_matrix |  |  | scifort_cluster_vq_vq_matrix |  | cluster_vq.vq_matrix |
| scifort_cluster_vq_bridge | vq_vector |  |  | scifort_cluster_vq_vq_vector |  | cluster_vq.vq_vector |
| scifort_cluster_vq_bridge | whiten_matrix |  |  | scifort_cluster_vq_whiten_matrix |  | cluster_vq.whiten_matrix |
| scifort_cluster_vq_bridge | whiten_vector |  |  | scifort_cluster_vq_whiten_vector |  | cluster_vq.whiten_vector |
| scifort_complex_associated_legendre_values_bridge | values_assoc_legendre_p |  |  | scifort_complex_assoc_legendre_p_f64 |  | complex_associated_legendre_values.assoc_legendre_p |
| scifort_complex_associated_legendre_values_bridge | values_assoc_legendre_p_all |  |  | scifort_complex_assoc_legendre_p_all_f64 |  | complex_associated_legendre_values.assoc_legendre_p_all |
| scifort_complex_associated_legendre_values_bridge | values_assoc_legendre_p_derivatives |  |  | scifort_complex_assoc_legendre_p_derivatives_f64 |  | complex_associated_legendre_values.assoc_legendre_p_derivatives |
| scifort_complex_associated_legendre_values_bridge | values_legendre_p |  |  | scifort_complex_legendre_p_f64 |  | complex_associated_legendre_values.legendre_p |
| scifort_complex_associated_legendre_values_bridge | values_legendre_p_all |  |  | scifort_complex_legendre_p_all_f64 |  | complex_associated_legendre_values.legendre_p_all |
| scifort_complex_associated_legendre_values_bridge | values_legendre_p_derivatives |  |  | scifort_complex_legendre_p_derivatives_f64 |  | complex_associated_legendre_values.legendre_p_derivatives |
| scifort_complex_associated_legendre_values_bridge | values_lqmn |  |  | scifort_complex_lqmn_f64 |  | complex_associated_legendre_values.lqmn |
| scifort_complex_associated_legendre_values_bridge | values_lqn |  |  | scifort_complex_lqn_f64 |  | complex_associated_legendre_values.lqn |
| scifort_complex_bessel_derivatives_bridge | values_ivp_array |  |  | scifort_complex_ivp_array_f64 |  | complex_bessel_derivatives.ivp_array |
| scifort_complex_bessel_derivatives_bridge | values_jvp_array |  |  | scifort_complex_jvp_array_f64 |  | complex_bessel_derivatives.jvp_array |
| scifort_complex_bessel_derivatives_bridge | values_kvp_array |  |  | scifort_complex_kvp_array_f64 |  | complex_bessel_derivatives.kvp_array |
| scifort_complex_bessel_derivatives_bridge | values_yvp_array |  |  | scifort_complex_yvp_array_f64 |  | complex_bessel_derivatives.yvp_array |
| scifort_complex_bessel_values_bridge | values_iv_array |  |  | scifort_complex_iv_array_f64 |  | complex_bessel_values.iv_array |
| scifort_complex_bessel_values_bridge | values_ive_array |  |  | scifort_complex_ive_array_f64 |  | complex_bessel_values.ive_array |
| scifort_complex_bessel_values_bridge | values_jn_array |  |  | scifort_complex_jn_array_f64 |  | complex_bessel_values.jn_array |
| scifort_complex_bessel_values_bridge | values_jv_array |  |  | scifort_complex_jv_array_f64 |  | complex_bessel_values.jv_array |
| scifort_complex_bessel_values_bridge | values_jve_array |  |  | scifort_complex_jve_array_f64 |  | complex_bessel_values.jve_array |
| scifort_complex_bessel_values_bridge | values_kv_array |  |  | scifort_complex_kv_array_f64 |  | complex_bessel_values.kv_array |
| scifort_complex_bessel_values_bridge | values_kve_array |  |  | scifort_complex_kve_array_f64 |  | complex_bessel_values.kve_array |
| scifort_complex_bessel_values_bridge | values_yv_array |  |  | scifort_complex_yv_array_f64 |  | complex_bessel_values.yv_array |
| scifort_complex_bessel_values_bridge | values_yve_array |  |  | scifort_complex_yve_array_f64 |  | complex_bessel_values.yve_array |
| scifort_complex_bvp_bridge | complex_bvp_arrays |  |  | scifort_complex_bvp_arrays_f64 |  | complex_bvp.arrays |
| scifort_complex_bvp_bridge | complex_bvp_dense |  |  | scifort_complex_bvp_dense_f64 |  | complex_bvp.dense |
| scifort_complex_bvp_bridge | complex_bvp_destroy |  |  | scifort_complex_bvp_destroy_f64 |  | complex_bvp.destroy |
| scifort_complex_bvp_bridge | complex_bvp_info |  |  | scifort_complex_bvp_info_f64 |  | complex_bvp.info |
| scifort_complex_bvp_bridge | complex_bvp_message |  |  | scifort_complex_bvp_message_f64 |  | complex_bvp.message |
| scifort_complex_bvp_bridge | complex_bvp_solve |  |  | scifort_complex_bvp_solve_f64 |  | complex_bvp.solve |
| scifort_complex_carlson_values_bridge | values_elliprc_array |  |  | scifort_complex_elliprc_array_f64 |  | complex_carlson_values.elliprc_array |
| scifort_complex_carlson_values_bridge | values_elliprd_array |  |  | scifort_complex_elliprd_array_f64 |  | complex_carlson_values.elliprd_array |
| scifort_complex_carlson_values_bridge | values_elliprf_array |  |  | scifort_complex_elliprf_array_f64 |  | complex_carlson_values.elliprf_array |
| scifort_complex_carlson_values_bridge | values_elliprg_array |  |  | scifort_complex_elliprg_array_f64 |  | complex_carlson_values.elliprg_array |
| scifort_complex_carlson_values_bridge | values_elliprj_array |  |  | scifort_complex_elliprj_array_f64 |  | complex_carlson_values.elliprj_array |
| scifort_complex_digamma_values_bridge | values_digamma |  |  | scifort_complex_digamma_f64 |  | complex_digamma_values.digamma |
| scifort_complex_digamma_values_bridge | values_digamma_array |  |  | scifort_complex_digamma_array_f64 |  | complex_digamma_values.digamma_array |
| scifort_complex_digamma_values_bridge | values_psi |  |  | scifort_complex_psi_f64 |  | complex_digamma_values.psi |
| scifort_complex_digamma_values_bridge | values_psi_array |  |  | scifort_complex_psi_array_f64 |  | complex_digamma_values.psi_array |
| scifort_complex_elementary_values_bridge | values_expm1 |  |  | scifort_complex_expm1_f64 |  | complex_elementary_values.expm1 |
| scifort_complex_elementary_values_bridge | values_expm1_array |  |  | scifort_complex_expm1_array_f64 |  | complex_elementary_values.expm1_array |
| scifort_complex_elementary_values_bridge | values_log1p |  |  | scifort_complex_log1p_f64 |  | complex_elementary_values.log1p |
| scifort_complex_elementary_values_bridge | values_log1p_array |  |  | scifort_complex_log1p_array_f64 |  | complex_elementary_values.log1p_array |
| scifort_complex_elementary_values_bridge | values_log_ndtr |  |  | scifort_complex_log_ndtr_f64 |  | complex_elementary_values.log_ndtr |
| scifort_complex_elementary_values_bridge | values_log_ndtr_array |  |  | scifort_complex_log_ndtr_array_f64 |  | complex_elementary_values.log_ndtr_array |
| scifort_complex_elementary_values_bridge | values_ndtr |  |  | scifort_complex_ndtr_f64 |  | complex_elementary_values.ndtr |
| scifort_complex_elementary_values_bridge | values_ndtr_array |  |  | scifort_complex_ndtr_array_f64 |  | complex_elementary_values.ndtr_array |
| scifort_complex_elementary_values_bridge | values_xlog1py |  |  | scifort_complex_xlog1py_f64 |  | complex_elementary_values.xlog1py |
| scifort_complex_elementary_values_bridge | values_xlog1py_array |  |  | scifort_complex_xlog1py_array_f64 |  | complex_elementary_values.xlog1py_array |
| scifort_complex_elementary_values_bridge | values_xlogy |  |  | scifort_complex_xlogy_f64 |  | complex_elementary_values.xlogy |
| scifort_complex_elementary_values_bridge | values_xlogy_array |  |  | scifort_complex_xlogy_array_f64 |  | complex_elementary_values.xlogy_array |
| scifort_complex_error_values_bridge | values_dawsn |  |  | scifort_complex_dawsn_f64 |  | complex_error_values.dawsn |
| scifort_complex_error_values_bridge | values_dawsn_array |  |  | scifort_complex_dawsn_array_f64 |  | complex_error_values.dawsn_array |
| scifort_complex_error_values_bridge | values_erf |  |  | scifort_complex_erf_f64 |  | complex_error_values.erf |
| scifort_complex_error_values_bridge | values_erf_array |  |  | scifort_complex_erf_array_f64 |  | complex_error_values.erf_array |
| scifort_complex_error_values_bridge | values_erfc |  |  | scifort_complex_erfc_f64 |  | complex_error_values.erfc |
| scifort_complex_error_values_bridge | values_erfc_array |  |  | scifort_complex_erfc_array_f64 |  | complex_error_values.erfc_array |
| scifort_complex_error_values_bridge | values_erfcx |  |  | scifort_complex_erfcx_f64 |  | complex_error_values.erfcx |
| scifort_complex_error_values_bridge | values_erfcx_array |  |  | scifort_complex_erfcx_array_f64 |  | complex_error_values.erfcx_array |
| scifort_complex_error_values_bridge | values_erfi |  |  | scifort_complex_erfi_f64 |  | complex_error_values.erfi |
| scifort_complex_error_values_bridge | values_erfi_array |  |  | scifort_complex_erfi_array_f64 |  | complex_error_values.erfi_array |
| scifort_complex_error_values_bridge | values_fresnel |  |  | scifort_complex_fresnel_f64 |  | complex_error_values.fresnel |
| scifort_complex_error_values_bridge | values_fresnel_array |  |  | scifort_complex_fresnel_array_f64 |  | complex_error_values.fresnel_array |
| scifort_complex_error_values_bridge | values_modfresnelm |  |  | scifort_complex_modfresnelm_f64 |  | complex_error_values.modfresnelm |
| scifort_complex_error_values_bridge | values_modfresnelm_array |  |  | scifort_complex_modfresnelm_array_f64 |  | complex_error_values.modfresnelm_array |
| scifort_complex_error_values_bridge | values_modfresnelp |  |  | scifort_complex_modfresnelp_f64 |  | complex_error_values.modfresnelp |
| scifort_complex_error_values_bridge | values_modfresnelp_array |  |  | scifort_complex_modfresnelp_array_f64 |  | complex_error_values.modfresnelp_array |
| scifort_complex_error_values_bridge | values_voigt_profile |  |  | scifort_complex_voigt_profile_f64 |  | complex_error_values.voigt_profile |
| scifort_complex_error_values_bridge | values_voigt_profile_array |  |  | scifort_complex_voigt_profile_array_f64 |  | complex_error_values.voigt_profile_array |
| scifort_complex_error_values_bridge | values_wofz |  |  | scifort_complex_wofz_f64 |  | complex_error_values.wofz |
| scifort_complex_error_values_bridge | values_wofz_array |  |  | scifort_complex_wofz_array_f64 |  | complex_error_values.wofz_array |
| scifort_complex_exponential_values_bridge | values_exp1 |  |  | scifort_complex_exp1_f64 |  | complex_exponential_values.exp1 |
| scifort_complex_exponential_values_bridge | values_exp1_array |  |  | scifort_complex_exp1_array_f64 |  | complex_exponential_values.exp1_array |
| scifort_complex_exponential_values_bridge | values_expi |  |  | scifort_complex_expi_f64 |  | complex_exponential_values.expi |
| scifort_complex_exponential_values_bridge | values_expi_array |  |  | scifort_complex_expi_array_f64 |  | complex_exponential_values.expi_array |
| scifort_complex_gamma_values_bridge | values_gamma |  |  | scifort_complex_gamma_f64 |  | complex_gamma_values.gamma |
| scifort_complex_gamma_values_bridge | values_gamma_array |  |  | scifort_complex_gamma_array_f64 |  | complex_gamma_values.gamma_array |
| scifort_complex_gamma_values_bridge | values_loggamma |  |  | scifort_complex_loggamma_f64 |  | complex_gamma_values.loggamma |
| scifort_complex_gamma_values_bridge | values_loggamma_array |  |  | scifort_complex_loggamma_array_f64 |  | complex_gamma_values.loggamma_array |
| scifort_complex_gamma_values_bridge | values_rgamma |  |  | scifort_complex_rgamma_f64 |  | complex_gamma_values.rgamma |
| scifort_complex_gamma_values_bridge | values_rgamma_array |  |  | scifort_complex_rgamma_array_f64 |  | complex_gamma_values.rgamma_array |
| scifort_complex_hankel_values_bridge | values_h1vp_array |  |  | scifort_complex_h1vp_array_f64 |  | complex_hankel_values.h1vp_array |
| scifort_complex_hankel_values_bridge | values_h2vp_array |  |  | scifort_complex_h2vp_array_f64 |  | complex_hankel_values.h2vp_array |
| scifort_complex_hankel_values_bridge | values_hankel1_array |  |  | scifort_complex_hankel1_array_f64 |  | complex_hankel_values.hankel1_array |
| scifort_complex_hankel_values_bridge | values_hankel1e_array |  |  | scifort_complex_hankel1e_array_f64 |  | complex_hankel_values.hankel1e_array |
| scifort_complex_hankel_values_bridge | values_hankel2_array |  |  | scifort_complex_hankel2_array_f64 |  | complex_hankel_values.hankel2_array |
| scifort_complex_hankel_values_bridge | values_hankel2e_array |  |  | scifort_complex_hankel2e_array_f64 |  | complex_hankel_values.hankel2e_array |
| scifort_complex_hypergeometric_values_bridge | values_hyp0f1 |  |  | scifort_complex_hyp0f1_f64 |  | complex_hypergeometric_values.hyp0f1 |
| scifort_complex_hypergeometric_values_bridge | values_hyp0f1_array |  |  | scifort_complex_hyp0f1_array_f64 |  | complex_hypergeometric_values.hyp0f1_array |
| scifort_complex_hypergeometric_values_bridge | values_hyp1f1 |  |  | scifort_complex_hyp1f1_f64 |  | complex_hypergeometric_values.hyp1f1 |
| scifort_complex_hypergeometric_values_bridge | values_hyp1f1_array |  |  | scifort_complex_hyp1f1_array_f64 |  | complex_hypergeometric_values.hyp1f1_array |
| scifort_complex_hypergeometric_values_bridge | values_hyp2f1 |  |  | scifort_complex_hyp2f1_f64 |  | complex_hypergeometric_values.hyp2f1 |
| scifort_complex_hypergeometric_values_bridge | values_hyp2f1_array |  |  | scifort_complex_hyp2f1_array_f64 |  | complex_hypergeometric_values.hyp2f1_array |
| scifort_complex_ode_bridge | complex_ode_arrays |  |  | scifort_complex_ode_arrays_f64 |  | complex_ode.arrays |
| scifort_complex_ode_bridge | complex_ode_csc_arrays |  |  | scifort_complex_ode_csc_arrays_f64 |  | complex_ode.csc_arrays |
| scifort_complex_ode_bridge | complex_ode_csc_info |  |  | scifort_complex_ode_csc_info_f64 |  | complex_ode.csc_info |
| scifort_complex_ode_bridge | complex_ode_csc_make |  |  | scifort_complex_ode_csc_make_f64 |  | complex_ode.csc_make |
| scifort_complex_ode_bridge | complex_ode_csc_release |  |  | scifort_complex_ode_csc_release_f64 |  | complex_ode.csc_release |
| scifort_complex_ode_bridge | complex_ode_dense |  |  | scifort_complex_ode_dense_f64 |  | complex_ode.dense |
| scifort_complex_ode_bridge | complex_ode_destroy |  |  | scifort_complex_ode_destroy_f64 |  | complex_ode.destroy |
| scifort_complex_ode_bridge | complex_ode_event |  |  | scifort_complex_ode_event_f64 |  | complex_ode.event |
| scifort_complex_ode_bridge | complex_ode_info |  |  | scifort_complex_ode_info_f64 |  | complex_ode.info |
| scifort_complex_ode_bridge | complex_ode_message |  |  | scifort_complex_ode_message_f64 |  | complex_ode.message |
| scifort_complex_ode_bridge | complex_ode_solve |  |  | scifort_complex_ode_solve_f64 |  | complex_ode.solve |
| scifort_complex_ode_bridge | complex_ode_solve_sparse |  |  | scifort_complex_ode_solve_sparse_f64 |  | complex_ode.solve_sparse |
| scifort_complex_polynomial_values_bridge | values_assoc_laguerre_array |  |  | scifort_complex_assoc_laguerre_array_f64 |  | complex_polynomial_values.assoc_laguerre_array |
| scifort_complex_polynomial_values_bridge | values_eval_chebyc_array |  |  | scifort_complex_eval_chebyc_array_f64 |  | complex_polynomial_values.eval_chebyc_array |
| scifort_complex_polynomial_values_bridge | values_eval_chebys_array |  |  | scifort_complex_eval_chebys_array_f64 |  | complex_polynomial_values.eval_chebys_array |
| scifort_complex_polynomial_values_bridge | values_eval_chebyt_array |  |  | scifort_complex_eval_chebyt_array_f64 |  | complex_polynomial_values.eval_chebyt_array |
| scifort_complex_polynomial_values_bridge | values_eval_chebyu_array |  |  | scifort_complex_eval_chebyu_array_f64 |  | complex_polynomial_values.eval_chebyu_array |
| scifort_complex_polynomial_values_bridge | values_eval_gegenbauer_array |  |  | scifort_complex_eval_gegenbauer_array_f64 |  | complex_polynomial_values.eval_gegenbauer_array |
| scifort_complex_polynomial_values_bridge | values_eval_genlaguerre_array |  |  | scifort_complex_eval_genlaguerre_array_f64 |  | complex_polynomial_values.eval_genlaguerre_array |
| scifort_complex_polynomial_values_bridge | values_eval_jacobi_array |  |  | scifort_complex_eval_jacobi_array_f64 |  | complex_polynomial_values.eval_jacobi_array |
| scifort_complex_polynomial_values_bridge | values_eval_laguerre_array |  |  | scifort_complex_eval_laguerre_array_f64 |  | complex_polynomial_values.eval_laguerre_array |
| scifort_complex_polynomial_values_bridge | values_eval_legendre_array |  |  | scifort_complex_eval_legendre_array_f64 |  | complex_polynomial_values.eval_legendre_array |
| scifort_complex_polynomial_values_bridge | values_eval_sh_chebyt_array |  |  | scifort_complex_eval_sh_chebyt_array_f64 |  | complex_polynomial_values.eval_sh_chebyt_array |
| scifort_complex_polynomial_values_bridge | values_eval_sh_chebyu_array |  |  | scifort_complex_eval_sh_chebyu_array_f64 |  | complex_polynomial_values.eval_sh_chebyu_array |
| scifort_complex_polynomial_values_bridge | values_eval_sh_jacobi_array |  |  | scifort_complex_eval_sh_jacobi_array_f64 |  | complex_polynomial_values.eval_sh_jacobi_array |
| scifort_complex_polynomial_values_bridge | values_eval_sh_legendre_array |  |  | scifort_complex_eval_sh_legendre_array_f64 |  | complex_polynomial_values.eval_sh_legendre_array |
| scifort_complex_reductions_bridge | values_log_softmax_1d |  |  | scifort_complex_log_softmax_1d_f64 |  | complex_reductions.log_softmax_1d |
| scifort_complex_reductions_bridge | values_log_softmax_2d |  |  | scifort_complex_log_softmax_2d_f64 |  | complex_reductions.log_softmax_2d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_10d |  |  | scifort_complex_log_softmax_axes_10d_f64 |  | complex_reductions.log_softmax_axes_10d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_11d |  |  | scifort_complex_log_softmax_axes_11d_f64 |  | complex_reductions.log_softmax_axes_11d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_12d |  |  | scifort_complex_log_softmax_axes_12d_f64 |  | complex_reductions.log_softmax_axes_12d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_13d |  |  | scifort_complex_log_softmax_axes_13d_f64 |  | complex_reductions.log_softmax_axes_13d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_14d |  |  | scifort_complex_log_softmax_axes_14d_f64 |  | complex_reductions.log_softmax_axes_14d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_15d |  |  | scifort_complex_log_softmax_axes_15d_f64 |  | complex_reductions.log_softmax_axes_15d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_2d |  |  | scifort_complex_log_softmax_axes_2d_f64 |  | complex_reductions.log_softmax_axes_2d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_3d |  |  | scifort_complex_log_softmax_axes_3d_f64 |  | complex_reductions.log_softmax_axes_3d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_4d |  |  | scifort_complex_log_softmax_axes_4d_f64 |  | complex_reductions.log_softmax_axes_4d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_5d |  |  | scifort_complex_log_softmax_axes_5d_f64 |  | complex_reductions.log_softmax_axes_5d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_6d |  |  | scifort_complex_log_softmax_axes_6d_f64 |  | complex_reductions.log_softmax_axes_6d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_7d |  |  | scifort_complex_log_softmax_axes_7d_f64 |  | complex_reductions.log_softmax_axes_7d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_8d |  |  | scifort_complex_log_softmax_axes_8d_f64 |  | complex_reductions.log_softmax_axes_8d |
| scifort_complex_reductions_bridge | values_log_softmax_axes_9d |  |  | scifort_complex_log_softmax_axes_9d_f64 |  | complex_reductions.log_softmax_axes_9d |
| scifort_complex_reductions_bridge | values_logsumexp_1d |  |  | scifort_complex_logsumexp_1d_f64 |  | complex_reductions.logsumexp_1d |
| scifort_complex_reductions_bridge | values_logsumexp_2d_all |  |  | scifort_complex_logsumexp_2d_all_f64 |  | complex_reductions.logsumexp_2d_all |
| scifort_complex_reductions_bridge | values_logsumexp_2d_columns |  |  | scifort_complex_logsumexp_2d_columns_f64 |  | complex_reductions.logsumexp_2d_columns |
| scifort_complex_reductions_bridge | values_logsumexp_2d_rows |  |  | scifort_complex_logsumexp_2d_rows_f64 |  | complex_reductions.logsumexp_2d_rows |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_10d |  |  | scifort_complex_logsumexp_keepdims_10d_f64 |  | complex_reductions.logsumexp_keepdims_10d |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_11d |  |  | scifort_complex_logsumexp_keepdims_11d_f64 |  | complex_reductions.logsumexp_keepdims_11d |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_12d |  |  | scifort_complex_logsumexp_keepdims_12d_f64 |  | complex_reductions.logsumexp_keepdims_12d |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_13d |  |  | scifort_complex_logsumexp_keepdims_13d_f64 |  | complex_reductions.logsumexp_keepdims_13d |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_14d |  |  | scifort_complex_logsumexp_keepdims_14d_f64 |  | complex_reductions.logsumexp_keepdims_14d |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_15d |  |  | scifort_complex_logsumexp_keepdims_15d_f64 |  | complex_reductions.logsumexp_keepdims_15d |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_2d |  |  | scifort_complex_logsumexp_keepdims_2d_f64 |  | complex_reductions.logsumexp_keepdims_2d |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_3d |  |  | scifort_complex_logsumexp_keepdims_3d_f64 |  | complex_reductions.logsumexp_keepdims_3d |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_4d |  |  | scifort_complex_logsumexp_keepdims_4d_f64 |  | complex_reductions.logsumexp_keepdims_4d |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_5d |  |  | scifort_complex_logsumexp_keepdims_5d_f64 |  | complex_reductions.logsumexp_keepdims_5d |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_6d |  |  | scifort_complex_logsumexp_keepdims_6d_f64 |  | complex_reductions.logsumexp_keepdims_6d |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_7d |  |  | scifort_complex_logsumexp_keepdims_7d_f64 |  | complex_reductions.logsumexp_keepdims_7d |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_8d |  |  | scifort_complex_logsumexp_keepdims_8d_f64 |  | complex_reductions.logsumexp_keepdims_8d |
| scifort_complex_reductions_bridge | values_logsumexp_keepdims_9d |  |  | scifort_complex_logsumexp_keepdims_9d_f64 |  | complex_reductions.logsumexp_keepdims_9d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_1d |  |  | scifort_complex_logsumexp_signed_1d_f64 |  | complex_reductions.logsumexp_signed_1d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_2d_all |  |  | scifort_complex_logsumexp_signed_2d_all_f64 |  | complex_reductions.logsumexp_signed_2d_all |
| scifort_complex_reductions_bridge | values_logsumexp_signed_2d_columns |  |  | scifort_complex_logsumexp_signed_2d_columns_f64 |  | complex_reductions.logsumexp_signed_2d_columns |
| scifort_complex_reductions_bridge | values_logsumexp_signed_2d_rows |  |  | scifort_complex_logsumexp_signed_2d_rows_f64 |  | complex_reductions.logsumexp_signed_2d_rows |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_10d |  |  | scifort_complex_logsumexp_signed_keepdims_10d_f64 |  | complex_reductions.logsumexp_signed_keepdims_10d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_11d |  |  | scifort_complex_logsumexp_signed_keepdims_11d_f64 |  | complex_reductions.logsumexp_signed_keepdims_11d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_12d |  |  | scifort_complex_logsumexp_signed_keepdims_12d_f64 |  | complex_reductions.logsumexp_signed_keepdims_12d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_13d |  |  | scifort_complex_logsumexp_signed_keepdims_13d_f64 |  | complex_reductions.logsumexp_signed_keepdims_13d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_14d |  |  | scifort_complex_logsumexp_signed_keepdims_14d_f64 |  | complex_reductions.logsumexp_signed_keepdims_14d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_15d |  |  | scifort_complex_logsumexp_signed_keepdims_15d_f64 |  | complex_reductions.logsumexp_signed_keepdims_15d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_2d |  |  | scifort_complex_logsumexp_signed_keepdims_2d_f64 |  | complex_reductions.logsumexp_signed_keepdims_2d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_3d |  |  | scifort_complex_logsumexp_signed_keepdims_3d_f64 |  | complex_reductions.logsumexp_signed_keepdims_3d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_4d |  |  | scifort_complex_logsumexp_signed_keepdims_4d_f64 |  | complex_reductions.logsumexp_signed_keepdims_4d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_5d |  |  | scifort_complex_logsumexp_signed_keepdims_5d_f64 |  | complex_reductions.logsumexp_signed_keepdims_5d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_6d |  |  | scifort_complex_logsumexp_signed_keepdims_6d_f64 |  | complex_reductions.logsumexp_signed_keepdims_6d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_7d |  |  | scifort_complex_logsumexp_signed_keepdims_7d_f64 |  | complex_reductions.logsumexp_signed_keepdims_7d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_8d |  |  | scifort_complex_logsumexp_signed_keepdims_8d_f64 |  | complex_reductions.logsumexp_signed_keepdims_8d |
| scifort_complex_reductions_bridge | values_logsumexp_signed_keepdims_9d |  |  | scifort_complex_logsumexp_signed_keepdims_9d_f64 |  | complex_reductions.logsumexp_signed_keepdims_9d |
| scifort_complex_reductions_bridge | values_softmax_1d |  |  | scifort_complex_softmax_1d_f64 |  | complex_reductions.softmax_1d |
| scifort_complex_reductions_bridge | values_softmax_2d |  |  | scifort_complex_softmax_2d_f64 |  | complex_reductions.softmax_2d |
| scifort_complex_reductions_bridge | values_softmax_axes_10d |  |  | scifort_complex_softmax_axes_10d_f64 |  | complex_reductions.softmax_axes_10d |
| scifort_complex_reductions_bridge | values_softmax_axes_11d |  |  | scifort_complex_softmax_axes_11d_f64 |  | complex_reductions.softmax_axes_11d |
| scifort_complex_reductions_bridge | values_softmax_axes_12d |  |  | scifort_complex_softmax_axes_12d_f64 |  | complex_reductions.softmax_axes_12d |
| scifort_complex_reductions_bridge | values_softmax_axes_13d |  |  | scifort_complex_softmax_axes_13d_f64 |  | complex_reductions.softmax_axes_13d |
| scifort_complex_reductions_bridge | values_softmax_axes_14d |  |  | scifort_complex_softmax_axes_14d_f64 |  | complex_reductions.softmax_axes_14d |
| scifort_complex_reductions_bridge | values_softmax_axes_15d |  |  | scifort_complex_softmax_axes_15d_f64 |  | complex_reductions.softmax_axes_15d |
| scifort_complex_reductions_bridge | values_softmax_axes_2d |  |  | scifort_complex_softmax_axes_2d_f64 |  | complex_reductions.softmax_axes_2d |
| scifort_complex_reductions_bridge | values_softmax_axes_3d |  |  | scifort_complex_softmax_axes_3d_f64 |  | complex_reductions.softmax_axes_3d |
| scifort_complex_reductions_bridge | values_softmax_axes_4d |  |  | scifort_complex_softmax_axes_4d_f64 |  | complex_reductions.softmax_axes_4d |
| scifort_complex_reductions_bridge | values_softmax_axes_5d |  |  | scifort_complex_softmax_axes_5d_f64 |  | complex_reductions.softmax_axes_5d |
| scifort_complex_reductions_bridge | values_softmax_axes_6d |  |  | scifort_complex_softmax_axes_6d_f64 |  | complex_reductions.softmax_axes_6d |
| scifort_complex_reductions_bridge | values_softmax_axes_7d |  |  | scifort_complex_softmax_axes_7d_f64 |  | complex_reductions.softmax_axes_7d |
| scifort_complex_reductions_bridge | values_softmax_axes_8d |  |  | scifort_complex_softmax_axes_8d_f64 |  | complex_reductions.softmax_axes_8d |
| scifort_complex_reductions_bridge | values_softmax_axes_9d |  |  | scifort_complex_softmax_axes_9d_f64 |  | complex_reductions.softmax_axes_9d |
| scifort_complex_sine_values_bridge | values_shichi |  |  | scifort_complex_shichi_f64 |  | complex_sine_values.shichi |
| scifort_complex_sine_values_bridge | values_shichi_array |  |  | scifort_complex_shichi_array_f64 |  | complex_sine_values.shichi_array |
| scifort_complex_sine_values_bridge | values_sici |  |  | scifort_complex_sici_f64 |  | complex_sine_values.sici |
| scifort_complex_sine_values_bridge | values_sici_array |  |  | scifort_complex_sici_array_f64 |  | complex_sine_values.sici_array |
| scifort_complex_spence_values_bridge | values_spence |  |  | scifort_complex_spence_f64 |  | complex_spence_values.spence |
| scifort_complex_spence_values_bridge | values_spence_array |  |  | scifort_complex_spence_array_f64 |  | complex_spence_values.spence_array |
| scifort_complex_spherical_bessel_values_bridge | values_spherical_in_array |  |  | scifort_complex_spherical_in_array_f64 |  | complex_spherical_bessel_values.spherical_in_array |
| scifort_complex_spherical_bessel_values_bridge | values_spherical_jn_array |  |  | scifort_complex_spherical_jn_array_f64 |  | complex_spherical_bessel_values.spherical_jn_array |
| scifort_complex_spherical_bessel_values_bridge | values_spherical_kn_array |  |  | scifort_complex_spherical_kn_array_f64 |  | complex_spherical_bessel_values.spherical_kn_array |
| scifort_complex_spherical_bessel_values_bridge | values_spherical_yn_array |  |  | scifort_complex_spherical_yn_array_f64 |  | complex_spherical_bessel_values.spherical_yn_array |
| scifort_complex_zeros_bridge | values_erf_zeros |  |  | scifort_erf_zeros_f64 |  | complex_zeros.erf_zeros |
| scifort_complex_zeros_bridge | values_fresnel_zeros |  |  | scifort_fresnel_zeros_f64 |  | complex_zeros.fresnel_zeros |
| scifort_complex_zeros_bridge | values_fresnelc_zeros |  |  | scifort_fresnelc_zeros_f64 |  | complex_zeros.fresnelc_zeros |
| scifort_complex_zeros_bridge | values_fresnels_zeros |  |  | scifort_fresnels_zeros_f64 |  | complex_zeros.fresnels_zeros |
| scifort_complex_zeta_values_bridge | values_zeta |  |  | scifort_complex_zeta_f64 |  | complex_zeta_values.zeta |
| scifort_complex_zeta_values_bridge | values_zeta_array |  |  | scifort_complex_zeta_array_f64 |  | complex_zeta_values.zeta_array |
| scifort_contingency_bridge | slices_association |  |  | scifort_association_slices_f64 |  | contingency_slices.association |
| scifort_contingency_bridge | slices_barnard_exact |  |  | scifort_barnard_exact_slices_f64 |  | contingency_slices.barnard_exact |
| scifort_contingency_bridge | slices_binomtest |  |  | scifort_binomtest_slices_f64 |  | contingency_slices.binomtest |
| scifort_contingency_bridge | slices_binomtest_proportion_ci |  |  | scifort_binomtest_proportion_ci_slices_f64 |  | contingency_slices.binomtest_proportion_ci |
| scifort_contingency_bridge | slices_boschloo_exact |  |  | scifort_boschloo_exact_slices_f64 |  | contingency_slices.boschloo_exact |
| scifort_contingency_bridge | slices_combine_pvalues |  |  | scifort_combine_pvalues_slices_f64 |  | contingency_slices.combine_pvalues |
| scifort_contingency_bridge | slices_false_discovery_control |  |  | scifort_false_discovery_control_slices_f64 |  | contingency_slices.false_discovery_control |
| scifort_contingency_bridge | slices_margins_integer |  |  | scifort_margins_integer_slices_f64 |  | contingency_slices.margins_integer |
| scifort_contingency_bridge | slices_margins_real |  |  | scifort_margins_real_slices_f64 |  | contingency_slices.margins_real |
| scifort_contingency_bridge | slices_odds_ratio |  |  | scifort_odds_ratio_slices_f64 |  | contingency_slices.odds_ratio |
| scifort_contingency_bridge | slices_odds_ratio_confidence_interval |  |  | scifort_odds_ratio_confidence_interval_slices_f64 |  | contingency_slices.odds_ratio_confidence_interval |
| scifort_contingency_bridge | slices_relative_risk |  |  | scifort_relative_risk_slices_f64 |  | contingency_slices.relative_risk |
| scifort_contingency_bridge | slices_relative_risk_confidence_interval |  |  | scifort_relative_risk_confidence_interval_slices_f64 |  | contingency_slices.relative_risk_confidence_interval |
| scifort_continuous_likelihood_bridge | likelihood_alpha_loglikelihood |  |  | scifort_alpha_loglikelihood_f64 |  | likelihood_bridge.alpha_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_alpha_nnlf |  |  | scifort_alpha_nnlf_f64 |  | likelihood_bridge.alpha_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_anglit_loglikelihood |  |  | scifort_anglit_loglikelihood_f64 |  | likelihood_bridge.anglit_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_anglit_nnlf |  |  | scifort_anglit_nnlf_f64 |  | likelihood_bridge.anglit_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_arcsine_loglikelihood |  |  | scifort_arcsine_loglikelihood_f64 |  | likelihood_bridge.arcsine_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_arcsine_nnlf |  |  | scifort_arcsine_nnlf_f64 |  | likelihood_bridge.arcsine_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_argus_loglikelihood |  |  | scifort_argus_loglikelihood_f64 |  | likelihood_bridge.argus_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_argus_nnlf |  |  | scifort_argus_nnlf_f64 |  | likelihood_bridge.argus_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_beta_loglikelihood |  |  | scifort_beta_loglikelihood_f64 |  | likelihood_bridge.beta_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_beta_nnlf |  |  | scifort_beta_nnlf_f64 |  | likelihood_bridge.beta_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_betaprime_loglikelihood |  |  | scifort_betaprime_loglikelihood_f64 |  | likelihood_bridge.betaprime_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_betaprime_nnlf |  |  | scifort_betaprime_nnlf_f64 |  | likelihood_bridge.betaprime_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_bradford_loglikelihood |  |  | scifort_bradford_loglikelihood_f64 |  | likelihood_bridge.bradford_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_bradford_nnlf |  |  | scifort_bradford_nnlf_f64 |  | likelihood_bridge.bradford_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_burr12_loglikelihood |  |  | scifort_burr12_loglikelihood_f64 |  | likelihood_bridge.burr12_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_burr12_nnlf |  |  | scifort_burr12_nnlf_f64 |  | likelihood_bridge.burr12_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_burr_loglikelihood |  |  | scifort_burr_loglikelihood_f64 |  | likelihood_bridge.burr_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_burr_nnlf |  |  | scifort_burr_nnlf_f64 |  | likelihood_bridge.burr_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_cauchy_loglikelihood |  |  | scifort_cauchy_loglikelihood_f64 |  | likelihood_bridge.cauchy_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_cauchy_nnlf |  |  | scifort_cauchy_nnlf_f64 |  | likelihood_bridge.cauchy_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_chi2_loglikelihood |  |  | scifort_chi2_loglikelihood_f64 |  | likelihood_bridge.chi2_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_chi2_nnlf |  |  | scifort_chi2_nnlf_f64 |  | likelihood_bridge.chi2_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_chi_loglikelihood |  |  | scifort_chi_loglikelihood_f64 |  | likelihood_bridge.chi_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_chi_nnlf |  |  | scifort_chi_nnlf_f64 |  | likelihood_bridge.chi_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_cosine_loglikelihood |  |  | scifort_cosine_loglikelihood_f64 |  | likelihood_bridge.cosine_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_cosine_nnlf |  |  | scifort_cosine_nnlf_f64 |  | likelihood_bridge.cosine_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_crystalball_loglikelihood |  |  | scifort_crystalball_loglikelihood_f64 |  | likelihood_bridge.crystalball_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_crystalball_nnlf |  |  | scifort_crystalball_nnlf_f64 |  | likelihood_bridge.crystalball_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_dgamma_loglikelihood |  |  | scifort_dgamma_loglikelihood_f64 |  | likelihood_bridge.dgamma_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_dgamma_nnlf |  |  | scifort_dgamma_nnlf_f64 |  | likelihood_bridge.dgamma_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_dpareto_lognorm_loglikelihood |  |  | scifort_dpareto_lognorm_loglikelihood_f64 |  | likelihood_bridge.dpareto_lognorm_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_dpareto_lognorm_nnlf |  |  | scifort_dpareto_lognorm_nnlf_f64 |  | likelihood_bridge.dpareto_lognorm_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_dweibull_loglikelihood |  |  | scifort_dweibull_loglikelihood_f64 |  | likelihood_bridge.dweibull_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_dweibull_nnlf |  |  | scifort_dweibull_nnlf_f64 |  | likelihood_bridge.dweibull_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_erlang_loglikelihood |  |  | scifort_erlang_loglikelihood_f64 |  | likelihood_bridge.erlang_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_erlang_nnlf |  |  | scifort_erlang_nnlf_f64 |  | likelihood_bridge.erlang_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_exponential_loglikelihood |  |  | scifort_exponential_loglikelihood_f64 |  | likelihood_bridge.exponential_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_exponential_nnlf |  |  | scifort_exponential_nnlf_f64 |  | likelihood_bridge.exponential_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_exponnorm_loglikelihood |  |  | scifort_exponnorm_loglikelihood_f64 |  | likelihood_bridge.exponnorm_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_exponnorm_nnlf |  |  | scifort_exponnorm_nnlf_f64 |  | likelihood_bridge.exponnorm_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_exponpow_loglikelihood |  |  | scifort_exponpow_loglikelihood_f64 |  | likelihood_bridge.exponpow_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_exponpow_nnlf |  |  | scifort_exponpow_nnlf_f64 |  | likelihood_bridge.exponpow_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_exponweib_loglikelihood |  |  | scifort_exponweib_loglikelihood_f64 |  | likelihood_bridge.exponweib_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_exponweib_nnlf |  |  | scifort_exponweib_nnlf_f64 |  | likelihood_bridge.exponweib_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_f_loglikelihood |  |  | scifort_f_loglikelihood_f64 |  | likelihood_bridge.f_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_f_nnlf |  |  | scifort_f_nnlf_f64 |  | likelihood_bridge.f_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_fatiguelife_loglikelihood |  |  | scifort_fatiguelife_loglikelihood_f64 |  | likelihood_bridge.fatiguelife_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_fatiguelife_nnlf |  |  | scifort_fatiguelife_nnlf_f64 |  | likelihood_bridge.fatiguelife_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_fisk_loglikelihood |  |  | scifort_fisk_loglikelihood_f64 |  | likelihood_bridge.fisk_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_fisk_nnlf |  |  | scifort_fisk_nnlf_f64 |  | likelihood_bridge.fisk_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_foldcauchy_loglikelihood |  |  | scifort_foldcauchy_loglikelihood_f64 |  | likelihood_bridge.foldcauchy_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_foldcauchy_nnlf |  |  | scifort_foldcauchy_nnlf_f64 |  | likelihood_bridge.foldcauchy_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_foldnorm_loglikelihood |  |  | scifort_foldnorm_loglikelihood_f64 |  | likelihood_bridge.foldnorm_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_foldnorm_nnlf |  |  | scifort_foldnorm_nnlf_f64 |  | likelihood_bridge.foldnorm_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_gamma_loglikelihood |  |  | scifort_gamma_loglikelihood_f64 |  | likelihood_bridge.gamma_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_gamma_nnlf |  |  | scifort_gamma_nnlf_f64 |  | likelihood_bridge.gamma_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_gausshyper_loglikelihood |  |  | scifort_gausshyper_loglikelihood_f64 |  | likelihood_bridge.gausshyper_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_gausshyper_nnlf |  |  | scifort_gausshyper_nnlf_f64 |  | likelihood_bridge.gausshyper_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_genexpon_loglikelihood |  |  | scifort_genexpon_loglikelihood_f64 |  | likelihood_bridge.genexpon_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_genexpon_nnlf |  |  | scifort_genexpon_nnlf_f64 |  | likelihood_bridge.genexpon_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_genextreme_loglikelihood |  |  | scifort_genextreme_loglikelihood_f64 |  | likelihood_bridge.genextreme_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_genextreme_nnlf |  |  | scifort_genextreme_nnlf_f64 |  | likelihood_bridge.genextreme_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_gengamma_loglikelihood |  |  | scifort_gengamma_loglikelihood_f64 |  | likelihood_bridge.gengamma_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_gengamma_nnlf |  |  | scifort_gengamma_nnlf_f64 |  | likelihood_bridge.gengamma_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_genhalflogistic_loglikelihood |  |  | scifort_genhalflogistic_loglikelihood_f64 |  | likelihood_bridge.genhalflogistic_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_genhalflogistic_nnlf |  |  | scifort_genhalflogistic_nnlf_f64 |  | likelihood_bridge.genhalflogistic_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_genhyperbolic_loglikelihood |  |  | scifort_genhyperbolic_loglikelihood_f64 |  | likelihood_bridge.genhyperbolic_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_genhyperbolic_nnlf |  |  | scifort_genhyperbolic_nnlf_f64 |  | likelihood_bridge.genhyperbolic_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_geninvgauss_loglikelihood |  |  | scifort_geninvgauss_loglikelihood_f64 |  | likelihood_bridge.geninvgauss_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_geninvgauss_nnlf |  |  | scifort_geninvgauss_nnlf_f64 |  | likelihood_bridge.geninvgauss_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_genlogistic_loglikelihood |  |  | scifort_genlogistic_loglikelihood_f64 |  | likelihood_bridge.genlogistic_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_genlogistic_nnlf |  |  | scifort_genlogistic_nnlf_f64 |  | likelihood_bridge.genlogistic_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_gennorm_loglikelihood |  |  | scifort_gennorm_loglikelihood_f64 |  | likelihood_bridge.gennorm_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_gennorm_nnlf |  |  | scifort_gennorm_nnlf_f64 |  | likelihood_bridge.gennorm_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_genpareto_loglikelihood |  |  | scifort_genpareto_loglikelihood_f64 |  | likelihood_bridge.genpareto_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_genpareto_nnlf |  |  | scifort_genpareto_nnlf_f64 |  | likelihood_bridge.genpareto_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_gibrat_loglikelihood |  |  | scifort_gibrat_loglikelihood_f64 |  | likelihood_bridge.gibrat_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_gibrat_nnlf |  |  | scifort_gibrat_nnlf_f64 |  | likelihood_bridge.gibrat_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_gompertz_loglikelihood |  |  | scifort_gompertz_loglikelihood_f64 |  | likelihood_bridge.gompertz_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_gompertz_nnlf |  |  | scifort_gompertz_nnlf_f64 |  | likelihood_bridge.gompertz_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_gumbel_l_loglikelihood |  |  | scifort_gumbel_l_loglikelihood_f64 |  | likelihood_bridge.gumbel_l_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_gumbel_l_nnlf |  |  | scifort_gumbel_l_nnlf_f64 |  | likelihood_bridge.gumbel_l_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_gumbel_r_loglikelihood |  |  | scifort_gumbel_r_loglikelihood_f64 |  | likelihood_bridge.gumbel_r_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_gumbel_r_nnlf |  |  | scifort_gumbel_r_nnlf_f64 |  | likelihood_bridge.gumbel_r_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_halfcauchy_loglikelihood |  |  | scifort_halfcauchy_loglikelihood_f64 |  | likelihood_bridge.halfcauchy_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_halfcauchy_nnlf |  |  | scifort_halfcauchy_nnlf_f64 |  | likelihood_bridge.halfcauchy_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_halfgennorm_loglikelihood |  |  | scifort_halfgennorm_loglikelihood_f64 |  | likelihood_bridge.halfgennorm_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_halfgennorm_nnlf |  |  | scifort_halfgennorm_nnlf_f64 |  | likelihood_bridge.halfgennorm_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_halflogistic_loglikelihood |  |  | scifort_halflogistic_loglikelihood_f64 |  | likelihood_bridge.halflogistic_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_halflogistic_nnlf |  |  | scifort_halflogistic_nnlf_f64 |  | likelihood_bridge.halflogistic_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_halfnorm_loglikelihood |  |  | scifort_halfnorm_loglikelihood_f64 |  | likelihood_bridge.halfnorm_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_halfnorm_nnlf |  |  | scifort_halfnorm_nnlf_f64 |  | likelihood_bridge.halfnorm_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_hypsecant_loglikelihood |  |  | scifort_hypsecant_loglikelihood_f64 |  | likelihood_bridge.hypsecant_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_hypsecant_nnlf |  |  | scifort_hypsecant_nnlf_f64 |  | likelihood_bridge.hypsecant_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_invgamma_loglikelihood |  |  | scifort_invgamma_loglikelihood_f64 |  | likelihood_bridge.invgamma_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_invgamma_nnlf |  |  | scifort_invgamma_nnlf_f64 |  | likelihood_bridge.invgamma_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_invgauss_loglikelihood |  |  | scifort_invgauss_loglikelihood_f64 |  | likelihood_bridge.invgauss_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_invgauss_nnlf |  |  | scifort_invgauss_nnlf_f64 |  | likelihood_bridge.invgauss_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_invweibull_loglikelihood |  |  | scifort_invweibull_loglikelihood_f64 |  | likelihood_bridge.invweibull_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_invweibull_nnlf |  |  | scifort_invweibull_nnlf_f64 |  | likelihood_bridge.invweibull_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_irwinhall_loglikelihood |  |  | scifort_irwinhall_loglikelihood_f64 |  | likelihood_bridge.irwinhall_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_irwinhall_nnlf |  |  | scifort_irwinhall_nnlf_f64 |  | likelihood_bridge.irwinhall_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_jf_skew_t_loglikelihood |  |  | scifort_jf_skew_t_loglikelihood_f64 |  | likelihood_bridge.jf_skew_t_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_jf_skew_t_nnlf |  |  | scifort_jf_skew_t_nnlf_f64 |  | likelihood_bridge.jf_skew_t_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_johnsonsb_loglikelihood |  |  | scifort_johnsonsb_loglikelihood_f64 |  | likelihood_bridge.johnsonsb_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_johnsonsb_nnlf |  |  | scifort_johnsonsb_nnlf_f64 |  | likelihood_bridge.johnsonsb_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_johnsonsu_loglikelihood |  |  | scifort_johnsonsu_loglikelihood_f64 |  | likelihood_bridge.johnsonsu_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_johnsonsu_nnlf |  |  | scifort_johnsonsu_nnlf_f64 |  | likelihood_bridge.johnsonsu_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_kappa3_loglikelihood |  |  | scifort_kappa3_loglikelihood_f64 |  | likelihood_bridge.kappa3_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_kappa3_nnlf |  |  | scifort_kappa3_nnlf_f64 |  | likelihood_bridge.kappa3_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_kappa4_loglikelihood |  |  | scifort_kappa4_loglikelihood_f64 |  | likelihood_bridge.kappa4_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_kappa4_nnlf |  |  | scifort_kappa4_nnlf_f64 |  | likelihood_bridge.kappa4_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_ksone_loglikelihood |  |  | scifort_ksone_loglikelihood_f64 |  | likelihood_bridge.ksone_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_ksone_nnlf |  |  | scifort_ksone_nnlf_f64 |  | likelihood_bridge.ksone_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_kstwo_loglikelihood |  |  | scifort_kstwo_loglikelihood_f64 |  | likelihood_bridge.kstwo_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_kstwo_nnlf |  |  | scifort_kstwo_nnlf_f64 |  | likelihood_bridge.kstwo_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_kstwobign_loglikelihood |  |  | scifort_kstwobign_loglikelihood_f64 |  | likelihood_bridge.kstwobign_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_kstwobign_nnlf |  |  | scifort_kstwobign_nnlf_f64 |  | likelihood_bridge.kstwobign_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_landau_loglikelihood |  |  | scifort_landau_loglikelihood_f64 |  | likelihood_bridge.landau_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_landau_nnlf |  |  | scifort_landau_nnlf_f64 |  | likelihood_bridge.landau_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_laplace_asymmetric_loglikelihood |  |  | scifort_laplace_asymmetric_loglikelihood_f64 |  | likelihood_bridge.laplace_asymmetric_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_laplace_asymmetric_nnlf |  |  | scifort_laplace_asymmetric_nnlf_f64 |  | likelihood_bridge.laplace_asymmetric_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_laplace_loglikelihood |  |  | scifort_laplace_loglikelihood_f64 |  | likelihood_bridge.laplace_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_laplace_nnlf |  |  | scifort_laplace_nnlf_f64 |  | likelihood_bridge.laplace_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_levy_l_loglikelihood |  |  | scifort_levy_l_loglikelihood_f64 |  | likelihood_bridge.levy_l_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_levy_l_nnlf |  |  | scifort_levy_l_nnlf_f64 |  | likelihood_bridge.levy_l_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_levy_loglikelihood |  |  | scifort_levy_loglikelihood_f64 |  | likelihood_bridge.levy_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_levy_nnlf |  |  | scifort_levy_nnlf_f64 |  | likelihood_bridge.levy_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_levy_stable_loglikelihood |  |  | scifort_levy_stable_loglikelihood_f64 |  | likelihood_bridge.levy_stable_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_levy_stable_nnlf |  |  | scifort_levy_stable_nnlf_f64 |  | likelihood_bridge.levy_stable_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_loggamma_loglikelihood |  |  | scifort_loggamma_loglikelihood_f64 |  | likelihood_bridge.loggamma_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_loggamma_nnlf |  |  | scifort_loggamma_nnlf_f64 |  | likelihood_bridge.loggamma_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_logistic_loglikelihood |  |  | scifort_logistic_loglikelihood_f64 |  | likelihood_bridge.logistic_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_logistic_nnlf |  |  | scifort_logistic_nnlf_f64 |  | likelihood_bridge.logistic_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_loglaplace_loglikelihood |  |  | scifort_loglaplace_loglikelihood_f64 |  | likelihood_bridge.loglaplace_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_loglaplace_nnlf |  |  | scifort_loglaplace_nnlf_f64 |  | likelihood_bridge.loglaplace_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_lognormal_loglikelihood |  |  | scifort_lognormal_loglikelihood_f64 |  | likelihood_bridge.lognormal_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_lognormal_nnlf |  |  | scifort_lognormal_nnlf_f64 |  | likelihood_bridge.lognormal_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_loguniform_loglikelihood |  |  | scifort_loguniform_loglikelihood_f64 |  | likelihood_bridge.loguniform_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_loguniform_nnlf |  |  | scifort_loguniform_nnlf_f64 |  | likelihood_bridge.loguniform_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_lomax_loglikelihood |  |  | scifort_lomax_loglikelihood_f64 |  | likelihood_bridge.lomax_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_lomax_nnlf |  |  | scifort_lomax_nnlf_f64 |  | likelihood_bridge.lomax_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_maxwell_loglikelihood |  |  | scifort_maxwell_loglikelihood_f64 |  | likelihood_bridge.maxwell_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_maxwell_nnlf |  |  | scifort_maxwell_nnlf_f64 |  | likelihood_bridge.maxwell_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_mielke_loglikelihood |  |  | scifort_mielke_loglikelihood_f64 |  | likelihood_bridge.mielke_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_mielke_nnlf |  |  | scifort_mielke_nnlf_f64 |  | likelihood_bridge.mielke_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_moyal_loglikelihood |  |  | scifort_moyal_loglikelihood_f64 |  | likelihood_bridge.moyal_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_moyal_nnlf |  |  | scifort_moyal_nnlf_f64 |  | likelihood_bridge.moyal_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_nakagami_loglikelihood |  |  | scifort_nakagami_loglikelihood_f64 |  | likelihood_bridge.nakagami_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_nakagami_nnlf |  |  | scifort_nakagami_nnlf_f64 |  | likelihood_bridge.nakagami_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_ncf_loglikelihood |  |  | scifort_ncf_loglikelihood_f64 |  | likelihood_bridge.ncf_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_ncf_nnlf |  |  | scifort_ncf_nnlf_f64 |  | likelihood_bridge.ncf_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_nct_loglikelihood |  |  | scifort_nct_loglikelihood_f64 |  | likelihood_bridge.nct_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_nct_nnlf |  |  | scifort_nct_nnlf_f64 |  | likelihood_bridge.nct_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_ncx2_loglikelihood |  |  | scifort_ncx2_loglikelihood_f64 |  | likelihood_bridge.ncx2_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_ncx2_nnlf |  |  | scifort_ncx2_nnlf_f64 |  | likelihood_bridge.ncx2_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_normal_loglikelihood |  |  | scifort_normal_loglikelihood_f64 |  | likelihood_bridge.normal_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_normal_nnlf |  |  | scifort_normal_nnlf_f64 |  | likelihood_bridge.normal_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_norminvgauss_loglikelihood |  |  | scifort_norminvgauss_loglikelihood_f64 |  | likelihood_bridge.norminvgauss_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_norminvgauss_nnlf |  |  | scifort_norminvgauss_nnlf_f64 |  | likelihood_bridge.norminvgauss_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_pareto_loglikelihood |  |  | scifort_pareto_loglikelihood_f64 |  | likelihood_bridge.pareto_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_pareto_nnlf |  |  | scifort_pareto_nnlf_f64 |  | likelihood_bridge.pareto_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_pearson3_loglikelihood |  |  | scifort_pearson3_loglikelihood_f64 |  | likelihood_bridge.pearson3_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_pearson3_nnlf |  |  | scifort_pearson3_nnlf_f64 |  | likelihood_bridge.pearson3_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_powerlaw_loglikelihood |  |  | scifort_powerlaw_loglikelihood_f64 |  | likelihood_bridge.powerlaw_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_powerlaw_nnlf |  |  | scifort_powerlaw_nnlf_f64 |  | likelihood_bridge.powerlaw_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_powerlognorm_loglikelihood |  |  | scifort_powerlognorm_loglikelihood_f64 |  | likelihood_bridge.powerlognorm_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_powerlognorm_nnlf |  |  | scifort_powerlognorm_nnlf_f64 |  | likelihood_bridge.powerlognorm_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_powernorm_loglikelihood |  |  | scifort_powernorm_loglikelihood_f64 |  | likelihood_bridge.powernorm_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_powernorm_nnlf |  |  | scifort_powernorm_nnlf_f64 |  | likelihood_bridge.powernorm_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_rayleigh_loglikelihood |  |  | scifort_rayleigh_loglikelihood_f64 |  | likelihood_bridge.rayleigh_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_rayleigh_nnlf |  |  | scifort_rayleigh_nnlf_f64 |  | likelihood_bridge.rayleigh_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_rdist_loglikelihood |  |  | scifort_rdist_loglikelihood_f64 |  | likelihood_bridge.rdist_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_rdist_nnlf |  |  | scifort_rdist_nnlf_f64 |  | likelihood_bridge.rdist_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_recipinvgauss_loglikelihood |  |  | scifort_recipinvgauss_loglikelihood_f64 |  | likelihood_bridge.recipinvgauss_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_recipinvgauss_nnlf |  |  | scifort_recipinvgauss_nnlf_f64 |  | likelihood_bridge.recipinvgauss_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_rel_breitwigner_loglikelihood |  |  | scifort_rel_breitwigner_loglikelihood_f64 |  | likelihood_bridge.rel_breitwigner_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_rel_breitwigner_nnlf |  |  | scifort_rel_breitwigner_nnlf_f64 |  | likelihood_bridge.rel_breitwigner_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_rice_loglikelihood |  |  | scifort_rice_loglikelihood_f64 |  | likelihood_bridge.rice_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_rice_nnlf |  |  | scifort_rice_nnlf_f64 |  | likelihood_bridge.rice_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_semicircular_loglikelihood |  |  | scifort_semicircular_loglikelihood_f64 |  | likelihood_bridge.semicircular_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_semicircular_nnlf |  |  | scifort_semicircular_nnlf_f64 |  | likelihood_bridge.semicircular_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_skewcauchy_loglikelihood |  |  | scifort_skewcauchy_loglikelihood_f64 |  | likelihood_bridge.skewcauchy_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_skewcauchy_nnlf |  |  | scifort_skewcauchy_nnlf_f64 |  | likelihood_bridge.skewcauchy_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_skewnorm_loglikelihood |  |  | scifort_skewnorm_loglikelihood_f64 |  | likelihood_bridge.skewnorm_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_skewnorm_nnlf |  |  | scifort_skewnorm_nnlf_f64 |  | likelihood_bridge.skewnorm_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_studentized_range_loglikelihood |  |  | scifort_studentized_range_loglikelihood_f64 |  | likelihood_bridge.studentized_range_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_studentized_range_nnlf |  |  | scifort_studentized_range_nnlf_f64 |  | likelihood_bridge.studentized_range_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_t_loglikelihood |  |  | scifort_t_loglikelihood_f64 |  | likelihood_bridge.t_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_t_nnlf |  |  | scifort_t_nnlf_f64 |  | likelihood_bridge.t_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_trapezoid_loglikelihood |  |  | scifort_trapezoid_loglikelihood_f64 |  | likelihood_bridge.trapezoid_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_trapezoid_nnlf |  |  | scifort_trapezoid_nnlf_f64 |  | likelihood_bridge.trapezoid_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_triang_loglikelihood |  |  | scifort_triang_loglikelihood_f64 |  | likelihood_bridge.triang_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_triang_nnlf |  |  | scifort_triang_nnlf_f64 |  | likelihood_bridge.triang_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_truncexpon_loglikelihood |  |  | scifort_truncexpon_loglikelihood_f64 |  | likelihood_bridge.truncexpon_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_truncexpon_nnlf |  |  | scifort_truncexpon_nnlf_f64 |  | likelihood_bridge.truncexpon_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_truncnorm_loglikelihood |  |  | scifort_truncnorm_loglikelihood_f64 |  | likelihood_bridge.truncnorm_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_truncnorm_nnlf |  |  | scifort_truncnorm_nnlf_f64 |  | likelihood_bridge.truncnorm_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_truncpareto_loglikelihood |  |  | scifort_truncpareto_loglikelihood_f64 |  | likelihood_bridge.truncpareto_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_truncpareto_nnlf |  |  | scifort_truncpareto_nnlf_f64 |  | likelihood_bridge.truncpareto_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_truncweibull_min_loglikelihood |  |  | scifort_truncweibull_min_loglikelihood_f64 |  | likelihood_bridge.truncweibull_min_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_truncweibull_min_nnlf |  |  | scifort_truncweibull_min_nnlf_f64 |  | likelihood_bridge.truncweibull_min_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_tukeylambda_loglikelihood |  |  | scifort_tukeylambda_loglikelihood_f64 |  | likelihood_bridge.tukeylambda_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_tukeylambda_nnlf |  |  | scifort_tukeylambda_nnlf_f64 |  | likelihood_bridge.tukeylambda_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_uniform_loglikelihood |  |  | scifort_uniform_loglikelihood_f64 |  | likelihood_bridge.uniform_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_uniform_nnlf |  |  | scifort_uniform_nnlf_f64 |  | likelihood_bridge.uniform_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_vonmises_line_loglikelihood |  |  | scifort_vonmises_line_loglikelihood_f64 |  | likelihood_bridge.vonmises_line_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_vonmises_line_nnlf |  |  | scifort_vonmises_line_nnlf_f64 |  | likelihood_bridge.vonmises_line_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_vonmises_loglikelihood |  |  | scifort_vonmises_loglikelihood_f64 |  | likelihood_bridge.vonmises_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_vonmises_nnlf |  |  | scifort_vonmises_nnlf_f64 |  | likelihood_bridge.vonmises_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_wald_loglikelihood |  |  | scifort_wald_loglikelihood_f64 |  | likelihood_bridge.wald_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_wald_nnlf |  |  | scifort_wald_nnlf_f64 |  | likelihood_bridge.wald_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_weibull_loglikelihood |  |  | scifort_weibull_loglikelihood_f64 |  | likelihood_bridge.weibull_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_weibull_max_loglikelihood |  |  | scifort_weibull_max_loglikelihood_f64 |  | likelihood_bridge.weibull_max_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_weibull_max_nnlf |  |  | scifort_weibull_max_nnlf_f64 |  | likelihood_bridge.weibull_max_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_weibull_nnlf |  |  | scifort_weibull_nnlf_f64 |  | likelihood_bridge.weibull_nnlf |
| scifort_continuous_likelihood_bridge | likelihood_wrapcauchy_loglikelihood |  |  | scifort_wrapcauchy_loglikelihood_f64 |  | likelihood_bridge.wrapcauchy_loglikelihood |
| scifort_continuous_likelihood_bridge | likelihood_wrapcauchy_nnlf |  |  | scifort_wrapcauchy_nnlf_f64 |  | likelihood_bridge.wrapcauchy_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_alpha_loglikelihood |  |  | scifort_alpha_loglikelihood_reduce_f64 |  | likelihood_nd.alpha_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_alpha_nnlf |  |  | scifort_alpha_nnlf_reduce_f64 |  | likelihood_nd.alpha_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_anglit_loglikelihood |  |  | scifort_anglit_loglikelihood_reduce_f64 |  | likelihood_nd.anglit_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_anglit_nnlf |  |  | scifort_anglit_nnlf_reduce_f64 |  | likelihood_nd.anglit_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_arcsine_loglikelihood |  |  | scifort_arcsine_loglikelihood_reduce_f64 |  | likelihood_nd.arcsine_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_arcsine_nnlf |  |  | scifort_arcsine_nnlf_reduce_f64 |  | likelihood_nd.arcsine_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_argus_loglikelihood |  |  | scifort_argus_loglikelihood_reduce_f64 |  | likelihood_nd.argus_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_argus_nnlf |  |  | scifort_argus_nnlf_reduce_f64 |  | likelihood_nd.argus_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_beta_loglikelihood |  |  | scifort_beta_loglikelihood_reduce_f64 |  | likelihood_nd.beta_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_beta_nnlf |  |  | scifort_beta_nnlf_reduce_f64 |  | likelihood_nd.beta_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_betaprime_loglikelihood |  |  | scifort_betaprime_loglikelihood_reduce_f64 |  | likelihood_nd.betaprime_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_betaprime_nnlf |  |  | scifort_betaprime_nnlf_reduce_f64 |  | likelihood_nd.betaprime_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_bradford_loglikelihood |  |  | scifort_bradford_loglikelihood_reduce_f64 |  | likelihood_nd.bradford_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_bradford_nnlf |  |  | scifort_bradford_nnlf_reduce_f64 |  | likelihood_nd.bradford_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_burr12_loglikelihood |  |  | scifort_burr12_loglikelihood_reduce_f64 |  | likelihood_nd.burr12_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_burr12_nnlf |  |  | scifort_burr12_nnlf_reduce_f64 |  | likelihood_nd.burr12_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_burr_loglikelihood |  |  | scifort_burr_loglikelihood_reduce_f64 |  | likelihood_nd.burr_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_burr_nnlf |  |  | scifort_burr_nnlf_reduce_f64 |  | likelihood_nd.burr_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_cauchy_loglikelihood |  |  | scifort_cauchy_loglikelihood_reduce_f64 |  | likelihood_nd.cauchy_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_cauchy_nnlf |  |  | scifort_cauchy_nnlf_reduce_f64 |  | likelihood_nd.cauchy_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_chi2_loglikelihood |  |  | scifort_chi2_loglikelihood_reduce_f64 |  | likelihood_nd.chi2_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_chi2_nnlf |  |  | scifort_chi2_nnlf_reduce_f64 |  | likelihood_nd.chi2_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_chi_loglikelihood |  |  | scifort_chi_loglikelihood_reduce_f64 |  | likelihood_nd.chi_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_chi_nnlf |  |  | scifort_chi_nnlf_reduce_f64 |  | likelihood_nd.chi_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_cosine_loglikelihood |  |  | scifort_cosine_loglikelihood_reduce_f64 |  | likelihood_nd.cosine_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_cosine_nnlf |  |  | scifort_cosine_nnlf_reduce_f64 |  | likelihood_nd.cosine_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_crystalball_loglikelihood |  |  | scifort_crystalball_loglikelihood_reduce_f64 |  | likelihood_nd.crystalball_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_crystalball_nnlf |  |  | scifort_crystalball_nnlf_reduce_f64 |  | likelihood_nd.crystalball_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_dgamma_loglikelihood |  |  | scifort_dgamma_loglikelihood_reduce_f64 |  | likelihood_nd.dgamma_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_dgamma_nnlf |  |  | scifort_dgamma_nnlf_reduce_f64 |  | likelihood_nd.dgamma_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_dpareto_lognorm_loglikelihood |  |  | scifort_dpareto_lognorm_loglikelihood_reduce_f64 |  | likelihood_nd.dpareto_lognorm_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_dpareto_lognorm_nnlf |  |  | scifort_dpareto_lognorm_nnlf_reduce_f64 |  | likelihood_nd.dpareto_lognorm_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_dweibull_loglikelihood |  |  | scifort_dweibull_loglikelihood_reduce_f64 |  | likelihood_nd.dweibull_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_dweibull_nnlf |  |  | scifort_dweibull_nnlf_reduce_f64 |  | likelihood_nd.dweibull_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_erlang_loglikelihood |  |  | scifort_erlang_loglikelihood_reduce_f64 |  | likelihood_nd.erlang_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_erlang_nnlf |  |  | scifort_erlang_nnlf_reduce_f64 |  | likelihood_nd.erlang_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_exponential_loglikelihood |  |  | scifort_exponential_loglikelihood_reduce_f64 |  | likelihood_nd.exponential_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_exponential_nnlf |  |  | scifort_exponential_nnlf_reduce_f64 |  | likelihood_nd.exponential_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_exponnorm_loglikelihood |  |  | scifort_exponnorm_loglikelihood_reduce_f64 |  | likelihood_nd.exponnorm_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_exponnorm_nnlf |  |  | scifort_exponnorm_nnlf_reduce_f64 |  | likelihood_nd.exponnorm_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_exponpow_loglikelihood |  |  | scifort_exponpow_loglikelihood_reduce_f64 |  | likelihood_nd.exponpow_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_exponpow_nnlf |  |  | scifort_exponpow_nnlf_reduce_f64 |  | likelihood_nd.exponpow_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_exponweib_loglikelihood |  |  | scifort_exponweib_loglikelihood_reduce_f64 |  | likelihood_nd.exponweib_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_exponweib_nnlf |  |  | scifort_exponweib_nnlf_reduce_f64 |  | likelihood_nd.exponweib_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_f_loglikelihood |  |  | scifort_f_loglikelihood_reduce_f64 |  | likelihood_nd.f_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_f_nnlf |  |  | scifort_f_nnlf_reduce_f64 |  | likelihood_nd.f_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_fatiguelife_loglikelihood |  |  | scifort_fatiguelife_loglikelihood_reduce_f64 |  | likelihood_nd.fatiguelife_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_fatiguelife_nnlf |  |  | scifort_fatiguelife_nnlf_reduce_f64 |  | likelihood_nd.fatiguelife_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_fisk_loglikelihood |  |  | scifort_fisk_loglikelihood_reduce_f64 |  | likelihood_nd.fisk_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_fisk_nnlf |  |  | scifort_fisk_nnlf_reduce_f64 |  | likelihood_nd.fisk_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_foldcauchy_loglikelihood |  |  | scifort_foldcauchy_loglikelihood_reduce_f64 |  | likelihood_nd.foldcauchy_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_foldcauchy_nnlf |  |  | scifort_foldcauchy_nnlf_reduce_f64 |  | likelihood_nd.foldcauchy_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_foldnorm_loglikelihood |  |  | scifort_foldnorm_loglikelihood_reduce_f64 |  | likelihood_nd.foldnorm_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_foldnorm_nnlf |  |  | scifort_foldnorm_nnlf_reduce_f64 |  | likelihood_nd.foldnorm_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gamma_loglikelihood |  |  | scifort_gamma_loglikelihood_reduce_f64 |  | likelihood_nd.gamma_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gamma_nnlf |  |  | scifort_gamma_nnlf_reduce_f64 |  | likelihood_nd.gamma_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gausshyper_loglikelihood |  |  | scifort_gausshyper_loglikelihood_reduce_f64 |  | likelihood_nd.gausshyper_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gausshyper_nnlf |  |  | scifort_gausshyper_nnlf_reduce_f64 |  | likelihood_nd.gausshyper_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_genexpon_loglikelihood |  |  | scifort_genexpon_loglikelihood_reduce_f64 |  | likelihood_nd.genexpon_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_genexpon_nnlf |  |  | scifort_genexpon_nnlf_reduce_f64 |  | likelihood_nd.genexpon_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_genextreme_loglikelihood |  |  | scifort_genextreme_loglikelihood_reduce_f64 |  | likelihood_nd.genextreme_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_genextreme_nnlf |  |  | scifort_genextreme_nnlf_reduce_f64 |  | likelihood_nd.genextreme_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gengamma_loglikelihood |  |  | scifort_gengamma_loglikelihood_reduce_f64 |  | likelihood_nd.gengamma_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gengamma_nnlf |  |  | scifort_gengamma_nnlf_reduce_f64 |  | likelihood_nd.gengamma_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_genhalflogistic_loglikelihood |  |  | scifort_genhalflogistic_loglikelihood_reduce_f64 |  | likelihood_nd.genhalflogistic_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_genhalflogistic_nnlf |  |  | scifort_genhalflogistic_nnlf_reduce_f64 |  | likelihood_nd.genhalflogistic_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_genhyperbolic_loglikelihood |  |  | scifort_genhyperbolic_loglikelihood_reduce_f64 |  | likelihood_nd.genhyperbolic_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_genhyperbolic_nnlf |  |  | scifort_genhyperbolic_nnlf_reduce_f64 |  | likelihood_nd.genhyperbolic_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_geninvgauss_loglikelihood |  |  | scifort_geninvgauss_loglikelihood_reduce_f64 |  | likelihood_nd.geninvgauss_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_geninvgauss_nnlf |  |  | scifort_geninvgauss_nnlf_reduce_f64 |  | likelihood_nd.geninvgauss_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_genlogistic_loglikelihood |  |  | scifort_genlogistic_loglikelihood_reduce_f64 |  | likelihood_nd.genlogistic_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_genlogistic_nnlf |  |  | scifort_genlogistic_nnlf_reduce_f64 |  | likelihood_nd.genlogistic_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gennorm_loglikelihood |  |  | scifort_gennorm_loglikelihood_reduce_f64 |  | likelihood_nd.gennorm_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gennorm_nnlf |  |  | scifort_gennorm_nnlf_reduce_f64 |  | likelihood_nd.gennorm_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_genpareto_loglikelihood |  |  | scifort_genpareto_loglikelihood_reduce_f64 |  | likelihood_nd.genpareto_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_genpareto_nnlf |  |  | scifort_genpareto_nnlf_reduce_f64 |  | likelihood_nd.genpareto_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gibrat_loglikelihood |  |  | scifort_gibrat_loglikelihood_reduce_f64 |  | likelihood_nd.gibrat_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gibrat_nnlf |  |  | scifort_gibrat_nnlf_reduce_f64 |  | likelihood_nd.gibrat_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gompertz_loglikelihood |  |  | scifort_gompertz_loglikelihood_reduce_f64 |  | likelihood_nd.gompertz_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gompertz_nnlf |  |  | scifort_gompertz_nnlf_reduce_f64 |  | likelihood_nd.gompertz_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gumbel_l_loglikelihood |  |  | scifort_gumbel_l_loglikelihood_reduce_f64 |  | likelihood_nd.gumbel_l_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gumbel_l_nnlf |  |  | scifort_gumbel_l_nnlf_reduce_f64 |  | likelihood_nd.gumbel_l_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gumbel_r_loglikelihood |  |  | scifort_gumbel_r_loglikelihood_reduce_f64 |  | likelihood_nd.gumbel_r_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_gumbel_r_nnlf |  |  | scifort_gumbel_r_nnlf_reduce_f64 |  | likelihood_nd.gumbel_r_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_halfcauchy_loglikelihood |  |  | scifort_halfcauchy_loglikelihood_reduce_f64 |  | likelihood_nd.halfcauchy_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_halfcauchy_nnlf |  |  | scifort_halfcauchy_nnlf_reduce_f64 |  | likelihood_nd.halfcauchy_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_halfgennorm_loglikelihood |  |  | scifort_halfgennorm_loglikelihood_reduce_f64 |  | likelihood_nd.halfgennorm_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_halfgennorm_nnlf |  |  | scifort_halfgennorm_nnlf_reduce_f64 |  | likelihood_nd.halfgennorm_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_halflogistic_loglikelihood |  |  | scifort_halflogistic_loglikelihood_reduce_f64 |  | likelihood_nd.halflogistic_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_halflogistic_nnlf |  |  | scifort_halflogistic_nnlf_reduce_f64 |  | likelihood_nd.halflogistic_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_halfnorm_loglikelihood |  |  | scifort_halfnorm_loglikelihood_reduce_f64 |  | likelihood_nd.halfnorm_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_halfnorm_nnlf |  |  | scifort_halfnorm_nnlf_reduce_f64 |  | likelihood_nd.halfnorm_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_hypsecant_loglikelihood |  |  | scifort_hypsecant_loglikelihood_reduce_f64 |  | likelihood_nd.hypsecant_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_hypsecant_nnlf |  |  | scifort_hypsecant_nnlf_reduce_f64 |  | likelihood_nd.hypsecant_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_invgamma_loglikelihood |  |  | scifort_invgamma_loglikelihood_reduce_f64 |  | likelihood_nd.invgamma_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_invgamma_nnlf |  |  | scifort_invgamma_nnlf_reduce_f64 |  | likelihood_nd.invgamma_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_invgauss_loglikelihood |  |  | scifort_invgauss_loglikelihood_reduce_f64 |  | likelihood_nd.invgauss_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_invgauss_nnlf |  |  | scifort_invgauss_nnlf_reduce_f64 |  | likelihood_nd.invgauss_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_invweibull_loglikelihood |  |  | scifort_invweibull_loglikelihood_reduce_f64 |  | likelihood_nd.invweibull_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_invweibull_nnlf |  |  | scifort_invweibull_nnlf_reduce_f64 |  | likelihood_nd.invweibull_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_irwinhall_loglikelihood |  |  | scifort_irwinhall_loglikelihood_reduce_f64 |  | likelihood_nd.irwinhall_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_irwinhall_nnlf |  |  | scifort_irwinhall_nnlf_reduce_f64 |  | likelihood_nd.irwinhall_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_jf_skew_t_loglikelihood |  |  | scifort_jf_skew_t_loglikelihood_reduce_f64 |  | likelihood_nd.jf_skew_t_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_jf_skew_t_nnlf |  |  | scifort_jf_skew_t_nnlf_reduce_f64 |  | likelihood_nd.jf_skew_t_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_johnsonsb_loglikelihood |  |  | scifort_johnsonsb_loglikelihood_reduce_f64 |  | likelihood_nd.johnsonsb_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_johnsonsb_nnlf |  |  | scifort_johnsonsb_nnlf_reduce_f64 |  | likelihood_nd.johnsonsb_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_johnsonsu_loglikelihood |  |  | scifort_johnsonsu_loglikelihood_reduce_f64 |  | likelihood_nd.johnsonsu_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_johnsonsu_nnlf |  |  | scifort_johnsonsu_nnlf_reduce_f64 |  | likelihood_nd.johnsonsu_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_kappa3_loglikelihood |  |  | scifort_kappa3_loglikelihood_reduce_f64 |  | likelihood_nd.kappa3_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_kappa3_nnlf |  |  | scifort_kappa3_nnlf_reduce_f64 |  | likelihood_nd.kappa3_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_kappa4_loglikelihood |  |  | scifort_kappa4_loglikelihood_reduce_f64 |  | likelihood_nd.kappa4_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_kappa4_nnlf |  |  | scifort_kappa4_nnlf_reduce_f64 |  | likelihood_nd.kappa4_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_ksone_loglikelihood |  |  | scifort_ksone_loglikelihood_reduce_f64 |  | likelihood_nd.ksone_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_ksone_nnlf |  |  | scifort_ksone_nnlf_reduce_f64 |  | likelihood_nd.ksone_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_kstwo_loglikelihood |  |  | scifort_kstwo_loglikelihood_reduce_f64 |  | likelihood_nd.kstwo_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_kstwo_nnlf |  |  | scifort_kstwo_nnlf_reduce_f64 |  | likelihood_nd.kstwo_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_kstwobign_loglikelihood |  |  | scifort_kstwobign_loglikelihood_reduce_f64 |  | likelihood_nd.kstwobign_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_kstwobign_nnlf |  |  | scifort_kstwobign_nnlf_reduce_f64 |  | likelihood_nd.kstwobign_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_landau_loglikelihood |  |  | scifort_landau_loglikelihood_reduce_f64 |  | likelihood_nd.landau_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_landau_nnlf |  |  | scifort_landau_nnlf_reduce_f64 |  | likelihood_nd.landau_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_laplace_asymmetric_loglikelihood |  |  | scifort_laplace_asymmetric_loglikelihood_reduce_f64 |  | likelihood_nd.laplace_asymmetric_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_laplace_asymmetric_nnlf |  |  | scifort_laplace_asymmetric_nnlf_reduce_f64 |  | likelihood_nd.laplace_asymmetric_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_laplace_loglikelihood |  |  | scifort_laplace_loglikelihood_reduce_f64 |  | likelihood_nd.laplace_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_laplace_nnlf |  |  | scifort_laplace_nnlf_reduce_f64 |  | likelihood_nd.laplace_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_levy_l_loglikelihood |  |  | scifort_levy_l_loglikelihood_reduce_f64 |  | likelihood_nd.levy_l_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_levy_l_nnlf |  |  | scifort_levy_l_nnlf_reduce_f64 |  | likelihood_nd.levy_l_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_levy_loglikelihood |  |  | scifort_levy_loglikelihood_reduce_f64 |  | likelihood_nd.levy_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_levy_nnlf |  |  | scifort_levy_nnlf_reduce_f64 |  | likelihood_nd.levy_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_levy_stable_loglikelihood |  |  | scifort_levy_stable_loglikelihood_reduce_f64 |  | likelihood_nd.levy_stable_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_levy_stable_nnlf |  |  | scifort_levy_stable_nnlf_reduce_f64 |  | likelihood_nd.levy_stable_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_loggamma_loglikelihood |  |  | scifort_loggamma_loglikelihood_reduce_f64 |  | likelihood_nd.loggamma_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_loggamma_nnlf |  |  | scifort_loggamma_nnlf_reduce_f64 |  | likelihood_nd.loggamma_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_logistic_loglikelihood |  |  | scifort_logistic_loglikelihood_reduce_f64 |  | likelihood_nd.logistic_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_logistic_nnlf |  |  | scifort_logistic_nnlf_reduce_f64 |  | likelihood_nd.logistic_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_loglaplace_loglikelihood |  |  | scifort_loglaplace_loglikelihood_reduce_f64 |  | likelihood_nd.loglaplace_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_loglaplace_nnlf |  |  | scifort_loglaplace_nnlf_reduce_f64 |  | likelihood_nd.loglaplace_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_lognormal_loglikelihood |  |  | scifort_lognormal_loglikelihood_reduce_f64 |  | likelihood_nd.lognormal_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_lognormal_nnlf |  |  | scifort_lognormal_nnlf_reduce_f64 |  | likelihood_nd.lognormal_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_loguniform_loglikelihood |  |  | scifort_loguniform_loglikelihood_reduce_f64 |  | likelihood_nd.loguniform_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_loguniform_nnlf |  |  | scifort_loguniform_nnlf_reduce_f64 |  | likelihood_nd.loguniform_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_lomax_loglikelihood |  |  | scifort_lomax_loglikelihood_reduce_f64 |  | likelihood_nd.lomax_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_lomax_nnlf |  |  | scifort_lomax_nnlf_reduce_f64 |  | likelihood_nd.lomax_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_maxwell_loglikelihood |  |  | scifort_maxwell_loglikelihood_reduce_f64 |  | likelihood_nd.maxwell_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_maxwell_nnlf |  |  | scifort_maxwell_nnlf_reduce_f64 |  | likelihood_nd.maxwell_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_mielke_loglikelihood |  |  | scifort_mielke_loglikelihood_reduce_f64 |  | likelihood_nd.mielke_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_mielke_nnlf |  |  | scifort_mielke_nnlf_reduce_f64 |  | likelihood_nd.mielke_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_moyal_loglikelihood |  |  | scifort_moyal_loglikelihood_reduce_f64 |  | likelihood_nd.moyal_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_moyal_nnlf |  |  | scifort_moyal_nnlf_reduce_f64 |  | likelihood_nd.moyal_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_nakagami_loglikelihood |  |  | scifort_nakagami_loglikelihood_reduce_f64 |  | likelihood_nd.nakagami_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_nakagami_nnlf |  |  | scifort_nakagami_nnlf_reduce_f64 |  | likelihood_nd.nakagami_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_ncf_loglikelihood |  |  | scifort_ncf_loglikelihood_reduce_f64 |  | likelihood_nd.ncf_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_ncf_nnlf |  |  | scifort_ncf_nnlf_reduce_f64 |  | likelihood_nd.ncf_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_nct_loglikelihood |  |  | scifort_nct_loglikelihood_reduce_f64 |  | likelihood_nd.nct_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_nct_nnlf |  |  | scifort_nct_nnlf_reduce_f64 |  | likelihood_nd.nct_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_ncx2_loglikelihood |  |  | scifort_ncx2_loglikelihood_reduce_f64 |  | likelihood_nd.ncx2_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_ncx2_nnlf |  |  | scifort_ncx2_nnlf_reduce_f64 |  | likelihood_nd.ncx2_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_normal_loglikelihood |  |  | scifort_normal_loglikelihood_reduce_f64 |  | likelihood_nd.normal_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_normal_nnlf |  |  | scifort_normal_nnlf_reduce_f64 |  | likelihood_nd.normal_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_norminvgauss_loglikelihood |  |  | scifort_norminvgauss_loglikelihood_reduce_f64 |  | likelihood_nd.norminvgauss_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_norminvgauss_nnlf |  |  | scifort_norminvgauss_nnlf_reduce_f64 |  | likelihood_nd.norminvgauss_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_pareto_loglikelihood |  |  | scifort_pareto_loglikelihood_reduce_f64 |  | likelihood_nd.pareto_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_pareto_nnlf |  |  | scifort_pareto_nnlf_reduce_f64 |  | likelihood_nd.pareto_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_pearson3_loglikelihood |  |  | scifort_pearson3_loglikelihood_reduce_f64 |  | likelihood_nd.pearson3_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_pearson3_nnlf |  |  | scifort_pearson3_nnlf_reduce_f64 |  | likelihood_nd.pearson3_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_powerlaw_loglikelihood |  |  | scifort_powerlaw_loglikelihood_reduce_f64 |  | likelihood_nd.powerlaw_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_powerlaw_nnlf |  |  | scifort_powerlaw_nnlf_reduce_f64 |  | likelihood_nd.powerlaw_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_powerlognorm_loglikelihood |  |  | scifort_powerlognorm_loglikelihood_reduce_f64 |  | likelihood_nd.powerlognorm_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_powerlognorm_nnlf |  |  | scifort_powerlognorm_nnlf_reduce_f64 |  | likelihood_nd.powerlognorm_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_powernorm_loglikelihood |  |  | scifort_powernorm_loglikelihood_reduce_f64 |  | likelihood_nd.powernorm_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_powernorm_nnlf |  |  | scifort_powernorm_nnlf_reduce_f64 |  | likelihood_nd.powernorm_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_rayleigh_loglikelihood |  |  | scifort_rayleigh_loglikelihood_reduce_f64 |  | likelihood_nd.rayleigh_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_rayleigh_nnlf |  |  | scifort_rayleigh_nnlf_reduce_f64 |  | likelihood_nd.rayleigh_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_rdist_loglikelihood |  |  | scifort_rdist_loglikelihood_reduce_f64 |  | likelihood_nd.rdist_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_rdist_nnlf |  |  | scifort_rdist_nnlf_reduce_f64 |  | likelihood_nd.rdist_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_recipinvgauss_loglikelihood |  |  | scifort_recipinvgauss_loglikelihood_reduce_f64 |  | likelihood_nd.recipinvgauss_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_recipinvgauss_nnlf |  |  | scifort_recipinvgauss_nnlf_reduce_f64 |  | likelihood_nd.recipinvgauss_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_rel_breitwigner_loglikelihood |  |  | scifort_rel_breitwigner_loglikelihood_reduce_f64 |  | likelihood_nd.rel_breitwigner_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_rel_breitwigner_nnlf |  |  | scifort_rel_breitwigner_nnlf_reduce_f64 |  | likelihood_nd.rel_breitwigner_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_rice_loglikelihood |  |  | scifort_rice_loglikelihood_reduce_f64 |  | likelihood_nd.rice_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_rice_nnlf |  |  | scifort_rice_nnlf_reduce_f64 |  | likelihood_nd.rice_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_semicircular_loglikelihood |  |  | scifort_semicircular_loglikelihood_reduce_f64 |  | likelihood_nd.semicircular_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_semicircular_nnlf |  |  | scifort_semicircular_nnlf_reduce_f64 |  | likelihood_nd.semicircular_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_skewcauchy_loglikelihood |  |  | scifort_skewcauchy_loglikelihood_reduce_f64 |  | likelihood_nd.skewcauchy_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_skewcauchy_nnlf |  |  | scifort_skewcauchy_nnlf_reduce_f64 |  | likelihood_nd.skewcauchy_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_skewnorm_loglikelihood |  |  | scifort_skewnorm_loglikelihood_reduce_f64 |  | likelihood_nd.skewnorm_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_skewnorm_nnlf |  |  | scifort_skewnorm_nnlf_reduce_f64 |  | likelihood_nd.skewnorm_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_studentized_range_loglikelihood |  |  | scifort_studentized_range_loglikelihood_reduce_f64 |  | likelihood_nd.studentized_range_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_studentized_range_nnlf |  |  | scifort_studentized_range_nnlf_reduce_f64 |  | likelihood_nd.studentized_range_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_t_loglikelihood |  |  | scifort_t_loglikelihood_reduce_f64 |  | likelihood_nd.t_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_t_nnlf |  |  | scifort_t_nnlf_reduce_f64 |  | likelihood_nd.t_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_trapezoid_loglikelihood |  |  | scifort_trapezoid_loglikelihood_reduce_f64 |  | likelihood_nd.trapezoid_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_trapezoid_nnlf |  |  | scifort_trapezoid_nnlf_reduce_f64 |  | likelihood_nd.trapezoid_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_triang_loglikelihood |  |  | scifort_triang_loglikelihood_reduce_f64 |  | likelihood_nd.triang_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_triang_nnlf |  |  | scifort_triang_nnlf_reduce_f64 |  | likelihood_nd.triang_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_truncexpon_loglikelihood |  |  | scifort_truncexpon_loglikelihood_reduce_f64 |  | likelihood_nd.truncexpon_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_truncexpon_nnlf |  |  | scifort_truncexpon_nnlf_reduce_f64 |  | likelihood_nd.truncexpon_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_truncnorm_loglikelihood |  |  | scifort_truncnorm_loglikelihood_reduce_f64 |  | likelihood_nd.truncnorm_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_truncnorm_nnlf |  |  | scifort_truncnorm_nnlf_reduce_f64 |  | likelihood_nd.truncnorm_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_truncpareto_loglikelihood |  |  | scifort_truncpareto_loglikelihood_reduce_f64 |  | likelihood_nd.truncpareto_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_truncpareto_nnlf |  |  | scifort_truncpareto_nnlf_reduce_f64 |  | likelihood_nd.truncpareto_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_truncweibull_min_loglikelihood |  |  | scifort_truncweibull_min_loglikelihood_reduce_f64 |  | likelihood_nd.truncweibull_min_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_truncweibull_min_nnlf |  |  | scifort_truncweibull_min_nnlf_reduce_f64 |  | likelihood_nd.truncweibull_min_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_tukeylambda_loglikelihood |  |  | scifort_tukeylambda_loglikelihood_reduce_f64 |  | likelihood_nd.tukeylambda_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_tukeylambda_nnlf |  |  | scifort_tukeylambda_nnlf_reduce_f64 |  | likelihood_nd.tukeylambda_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_uniform_loglikelihood |  |  | scifort_uniform_loglikelihood_reduce_f64 |  | likelihood_nd.uniform_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_uniform_nnlf |  |  | scifort_uniform_nnlf_reduce_f64 |  | likelihood_nd.uniform_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_vonmises_line_loglikelihood |  |  | scifort_vonmises_line_loglikelihood_reduce_f64 |  | likelihood_nd.vonmises_line_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_vonmises_line_nnlf |  |  | scifort_vonmises_line_nnlf_reduce_f64 |  | likelihood_nd.vonmises_line_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_vonmises_loglikelihood |  |  | scifort_vonmises_loglikelihood_reduce_f64 |  | likelihood_nd.vonmises_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_vonmises_nnlf |  |  | scifort_vonmises_nnlf_reduce_f64 |  | likelihood_nd.vonmises_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_wald_loglikelihood |  |  | scifort_wald_loglikelihood_reduce_f64 |  | likelihood_nd.wald_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_wald_nnlf |  |  | scifort_wald_nnlf_reduce_f64 |  | likelihood_nd.wald_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_weibull_loglikelihood |  |  | scifort_weibull_loglikelihood_reduce_f64 |  | likelihood_nd.weibull_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_weibull_max_loglikelihood |  |  | scifort_weibull_max_loglikelihood_reduce_f64 |  | likelihood_nd.weibull_max_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_weibull_max_nnlf |  |  | scifort_weibull_max_nnlf_reduce_f64 |  | likelihood_nd.weibull_max_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_weibull_nnlf |  |  | scifort_weibull_nnlf_reduce_f64 |  | likelihood_nd.weibull_nnlf |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_wrapcauchy_loglikelihood |  |  | scifort_wrapcauchy_loglikelihood_reduce_f64 |  | likelihood_nd.wrapcauchy_loglikelihood |
| scifort_continuous_likelihood_nd_bridge | likelihood_nd_wrapcauchy_nnlf |  |  | scifort_wrapcauchy_nnlf_reduce_f64 |  | likelihood_nd.wrapcauchy_nnlf |
| scifort_cosine_probability_bridge | cosine_cdf | scifort_cosine_cdf_f64 | scifort_cosine_cdf_vec_f64 |  | scifort_cosine_cdf_elementwise_f64 | cosine.cdf |
| scifort_cosine_probability_bridge | cosine_isf | scifort_cosine_isf_f64 | scifort_cosine_isf_vec_f64 |  | scifort_cosine_isf_elementwise_f64 | cosine.isf |
| scifort_cosine_probability_bridge | cosine_logcdf | scifort_cosine_logcdf_f64 | scifort_cosine_logcdf_vec_f64 |  | scifort_cosine_logcdf_elementwise_f64 | cosine.logcdf |
| scifort_cosine_probability_bridge | cosine_logpdf | scifort_cosine_logpdf_f64 | scifort_cosine_logpdf_vec_f64 |  | scifort_cosine_logpdf_elementwise_f64 | cosine.logpdf |
| scifort_cosine_probability_bridge | cosine_logsf | scifort_cosine_logsf_f64 | scifort_cosine_logsf_vec_f64 |  | scifort_cosine_logsf_elementwise_f64 | cosine.logsf |
| scifort_cosine_probability_bridge | cosine_pdf | scifort_cosine_pdf_f64 | scifort_cosine_pdf_vec_f64 |  | scifort_cosine_pdf_elementwise_f64 | cosine.pdf |
| scifort_cosine_probability_bridge | cosine_ppf | scifort_cosine_ppf_f64 | scifort_cosine_ppf_vec_f64 |  | scifort_cosine_ppf_elementwise_f64 | cosine.ppf |
| scifort_cosine_probability_bridge | cosine_sf | scifort_cosine_sf_f64 | scifort_cosine_sf_vec_f64 |  | scifort_cosine_sf_elementwise_f64 | cosine.sf |
| scifort_crystalball_probability_bridge | crystalball_cdf | scifort_crystalball_cdf_f64 | scifort_crystalball_cdf_vec_f64 |  | scifort_crystalball_cdf_elementwise_f64 | crystalball.cdf |
| scifort_crystalball_probability_bridge | crystalball_isf | scifort_crystalball_isf_f64 | scifort_crystalball_isf_vec_f64 |  | scifort_crystalball_isf_elementwise_f64 | crystalball.isf |
| scifort_crystalball_probability_bridge | crystalball_logcdf | scifort_crystalball_logcdf_f64 | scifort_crystalball_logcdf_vec_f64 |  | scifort_crystalball_logcdf_elementwise_f64 | crystalball.logcdf |
| scifort_crystalball_probability_bridge | crystalball_logpdf | scifort_crystalball_logpdf_f64 | scifort_crystalball_logpdf_vec_f64 |  | scifort_crystalball_logpdf_elementwise_f64 | crystalball.logpdf |
| scifort_crystalball_probability_bridge | crystalball_logsf | scifort_crystalball_logsf_f64 | scifort_crystalball_logsf_vec_f64 |  | scifort_crystalball_logsf_elementwise_f64 | crystalball.logsf |
| scifort_crystalball_probability_bridge | crystalball_pdf | scifort_crystalball_pdf_f64 | scifort_crystalball_pdf_vec_f64 |  | scifort_crystalball_pdf_elementwise_f64 | crystalball.pdf |
| scifort_crystalball_probability_bridge | crystalball_ppf | scifort_crystalball_ppf_f64 | scifort_crystalball_ppf_vec_f64 |  | scifort_crystalball_ppf_elementwise_f64 | crystalball.ppf |
| scifort_crystalball_probability_bridge | crystalball_sf | scifort_crystalball_sf_f64 | scifort_crystalball_sf_vec_f64 |  | scifort_crystalball_sf_elementwise_f64 | crystalball.sf |
| scifort_czt_plan_ownership | czt_create |  |  | scifort_czt_create_plan |  | czt_plan_ownership.czt_create |
| scifort_czt_plan_ownership | czt_destroy |  |  | scifort_czt_destroy_plan |  | czt_plan_ownership.czt_destroy |
| scifort_czt_plan_ownership | fb_owned_box_czt |  |  |  |  |  |
| scifort_czt_plan_ownership | fb_owned_box_zoom |  |  |  |  |  |
| scifort_czt_plan_ownership | fb_owned_type_czt |  |  |  |  |  |
| scifort_czt_plan_ownership | fb_owned_type_zoom |  |  |  |  |  |
| scifort_czt_plan_ownership | zoom_create |  |  | scifort_zoom_create_plan |  | czt_plan_ownership.zoom_create |
| scifort_czt_plan_ownership | zoom_destroy |  |  | scifort_zoom_destroy_plan |  | czt_plan_ownership.zoom_destroy |
| scifort_density_batch_bridge | density_invwishart_logpdf |  |  | scifort_invwishart_logpdf_batch_f64 |  | density_batch.invwishart_logpdf |
| scifort_density_batch_bridge | density_invwishart_pdf |  |  | scifort_invwishart_pdf_batch_f64 |  | density_batch.invwishart_pdf |
| scifort_density_batch_bridge | density_matrix_normal_logpdf |  |  | scifort_matrix_normal_logpdf_batch_f64 |  | density_batch.matrix_normal_logpdf |
| scifort_density_batch_bridge | density_matrix_normal_pdf |  |  | scifort_matrix_normal_pdf_batch_f64 |  | density_batch.matrix_normal_pdf |
| scifort_density_batch_bridge | density_matrix_t_logpdf |  |  | scifort_matrix_t_logpdf_batch_f64 |  | density_batch.matrix_t_logpdf |
| scifort_density_batch_bridge | density_matrix_t_pdf |  |  | scifort_matrix_t_pdf_batch_f64 |  | density_batch.matrix_t_pdf |
| scifort_density_batch_bridge | density_multivariate_normal_logpdf |  |  | scifort_multivariate_normal_logpdf_batch_f64 |  | density_batch.multivariate_normal_logpdf |
| scifort_density_batch_bridge | density_multivariate_normal_pdf |  |  | scifort_multivariate_normal_pdf_batch_f64 |  | density_batch.multivariate_normal_pdf |
| scifort_density_batch_bridge | density_multivariate_t_logpdf |  |  | scifort_multivariate_t_logpdf_batch_f64 |  | density_batch.multivariate_t_logpdf |
| scifort_density_batch_bridge | density_multivariate_t_pdf |  |  | scifort_multivariate_t_pdf_batch_f64 |  | density_batch.multivariate_t_pdf |
| scifort_density_batch_bridge | density_wishart_logpdf |  |  | scifort_wishart_logpdf_batch_f64 |  | density_batch.wishart_logpdf |
| scifort_density_batch_bridge | density_wishart_pdf |  |  | scifort_wishart_pdf_batch_f64 |  | density_batch.wishart_pdf |
| scifort_descriptive_results_bridge | slices_describe |  |  | scifort_descriptive_describe_slices_f64 |  | descriptive_slices.describe |
| scifort_descriptive_results_bridge | slices_mode |  |  | scifort_descriptive_mode_slices_f64 |  | descriptive_slices.mode |
| scifort_descriptive_results_bridge | slices_trim1 |  |  | scifort_descriptive_trim1_slices_f64 |  | descriptive_slices.trim1 |
| scifort_descriptive_results_bridge | slices_trimboth |  |  | scifort_descriptive_trimboth_slices_f64 |  | descriptive_slices.trimboth |
| scifort_descriptive_slices_bridge | slices_gmean |  |  | scifort_descriptive_gmean_slices_f64 |  | descriptive_slices.gmean |
| scifort_descriptive_slices_bridge | slices_gstd |  |  | scifort_descriptive_gstd_slices_f64 |  | descriptive_slices.gstd |
| scifort_descriptive_slices_bridge | slices_gzscore |  |  | scifort_descriptive_gzscore_slices_f64 |  | descriptive_slices.gzscore |
| scifort_descriptive_slices_bridge | slices_hmean |  |  | scifort_descriptive_hmean_slices_f64 |  | descriptive_slices.hmean |
| scifort_descriptive_slices_bridge | slices_iqr |  |  | scifort_descriptive_iqr_slices_f64 |  | descriptive_slices.iqr |
| scifort_descriptive_slices_bridge | slices_kurtosis |  |  | scifort_descriptive_kurtosis_slices_f64 |  | descriptive_slices.kurtosis |
| scifort_descriptive_slices_bridge | slices_median_abs_deviation |  |  | scifort_descriptive_median_abs_deviation_slices_f64 |  | descriptive_slices.median_abs_deviation |
| scifort_descriptive_slices_bridge | slices_moment |  |  | scifort_descriptive_moment_slices_f64 |  | descriptive_slices.moment |
| scifort_descriptive_slices_bridge | slices_pmean |  |  | scifort_descriptive_pmean_slices_f64 |  | descriptive_slices.pmean |
| scifort_descriptive_slices_bridge | slices_sem |  |  | scifort_descriptive_sem_slices_f64 |  | descriptive_slices.sem |
| scifort_descriptive_slices_bridge | slices_skew |  |  | scifort_descriptive_skew_slices_f64 |  | descriptive_slices.skew |
| scifort_descriptive_slices_bridge | slices_tmax |  |  | scifort_descriptive_tmax_slices_f64 |  | descriptive_slices.tmax |
| scifort_descriptive_slices_bridge | slices_tmean |  |  | scifort_descriptive_tmean_slices_f64 |  | descriptive_slices.tmean |
| scifort_descriptive_slices_bridge | slices_tmin |  |  | scifort_descriptive_tmin_slices_f64 |  | descriptive_slices.tmin |
| scifort_descriptive_slices_bridge | slices_trim_mean |  |  | scifort_descriptive_trim_mean_slices_f64 |  | descriptive_slices.trim_mean |
| scifort_descriptive_slices_bridge | slices_tsem |  |  | scifort_descriptive_tsem_slices_f64 |  | descriptive_slices.tsem |
| scifort_descriptive_slices_bridge | slices_tstd |  |  | scifort_descriptive_tstd_slices_f64 |  | descriptive_slices.tstd |
| scifort_descriptive_slices_bridge | slices_tvar |  |  | scifort_descriptive_tvar_slices_f64 |  | descriptive_slices.tvar |
| scifort_descriptive_slices_bridge | slices_variation |  |  | scifort_descriptive_variation_slices_f64 |  | descriptive_slices.variation |
| scifort_descriptive_slices_bridge | slices_zmap |  |  | scifort_descriptive_zmap_slices_f64 |  | descriptive_slices.zmap |
| scifort_descriptive_slices_bridge | slices_zscore |  |  | scifort_descriptive_zscore_slices_f64 |  | descriptive_slices.zscore |
| scifort_dgamma_probability_bridge | dgamma_cdf | scifort_dgamma_cdf_f64 | scifort_dgamma_cdf_vec_f64 |  | scifort_dgamma_cdf_elementwise_f64 | dgamma.cdf |
| scifort_dgamma_probability_bridge | dgamma_isf | scifort_dgamma_isf_f64 | scifort_dgamma_isf_vec_f64 |  | scifort_dgamma_isf_elementwise_f64 | dgamma.isf |
| scifort_dgamma_probability_bridge | dgamma_logcdf | scifort_dgamma_logcdf_f64 | scifort_dgamma_logcdf_vec_f64 |  | scifort_dgamma_logcdf_elementwise_f64 | dgamma.logcdf |
| scifort_dgamma_probability_bridge | dgamma_logpdf | scifort_dgamma_logpdf_f64 | scifort_dgamma_logpdf_vec_f64 |  | scifort_dgamma_logpdf_elementwise_f64 | dgamma.logpdf |
| scifort_dgamma_probability_bridge | dgamma_logsf | scifort_dgamma_logsf_f64 | scifort_dgamma_logsf_vec_f64 |  | scifort_dgamma_logsf_elementwise_f64 | dgamma.logsf |
| scifort_dgamma_probability_bridge | dgamma_pdf | scifort_dgamma_pdf_f64 | scifort_dgamma_pdf_vec_f64 |  | scifort_dgamma_pdf_elementwise_f64 | dgamma.pdf |
| scifort_dgamma_probability_bridge | dgamma_ppf | scifort_dgamma_ppf_f64 | scifort_dgamma_ppf_vec_f64 |  | scifort_dgamma_ppf_elementwise_f64 | dgamma.ppf |
| scifort_dgamma_probability_bridge | dgamma_sf | scifort_dgamma_sf_f64 | scifort_dgamma_sf_vec_f64 |  | scifort_dgamma_sf_elementwise_f64 | dgamma.sf |
| scifort_dirichlet | dirichlet_cov |  |  | scifort_dirichlet_cov_f64 |  | dirichlet.cov |
| scifort_dirichlet | dirichlet_entropy |  |  | scifort_dirichlet_entropy_f64 |  | dirichlet.entropy |
| scifort_dirichlet | dirichlet_logpdf |  |  | scifort_dirichlet_logpdf_f64 |  | dirichlet.logpdf |
| scifort_dirichlet | dirichlet_mean |  |  | scifort_dirichlet_mean_f64 |  | dirichlet.mean |
| scifort_dirichlet | dirichlet_pdf |  |  | scifort_dirichlet_pdf_f64 |  | dirichlet.pdf |
| scifort_dirichlet | dirichlet_rvs |  |  |  |  |  |
| scifort_dirichlet | dirichlet_rvs_array |  |  | scifort_dirichlet_rvs_array_f64 |  | dirichlet.rvs_array |
| scifort_dirichlet | dirichlet_status_invalid_parameter |  |  |  |  |  |
| scifort_dirichlet | dirichlet_status_invalid_shape |  |  |  |  |  |
| scifort_dirichlet | dirichlet_status_success |  |  |  |  |  |
| scifort_dirichlet | dirichlet_var |  |  | scifort_dirichlet_var_f64 |  | dirichlet.var |
| scifort_dirichlet_multinomial | dirichlet_multinomial_cov |  |  | scifort_dirichlet_multinomial_cov_f64 |  | dirichlet_multinomial.cov |
| scifort_dirichlet_multinomial | dirichlet_multinomial_logpmf |  |  | scifort_dirichlet_multinomial_logpmf_f64 |  | dirichlet_multinomial.logpmf |
| scifort_dirichlet_multinomial | dirichlet_multinomial_mean |  |  | scifort_dirichlet_multinomial_mean_f64 |  | dirichlet_multinomial.mean |
| scifort_dirichlet_multinomial | dirichlet_multinomial_pmf |  |  | scifort_dirichlet_multinomial_pmf_f64 |  | dirichlet_multinomial.pmf |
| scifort_dirichlet_multinomial | dirichlet_multinomial_var |  |  | scifort_dirichlet_multinomial_var_f64 |  | dirichlet_multinomial.var |
| scifort_discrete_likelihood_bridge | likelihood_bernoulli_loglikelihood |  |  | scifort_bernoulli_loglikelihood_f64 |  | likelihood_bridge.bernoulli_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_bernoulli_loglikelihood_int |  |  | scifort_bernoulli_loglikelihood_int_f64 |  | likelihood_bridge.bernoulli_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_bernoulli_nnlf |  |  | scifort_bernoulli_nnlf_f64 |  | likelihood_bridge.bernoulli_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_bernoulli_nnlf_int |  |  | scifort_bernoulli_nnlf_int_f64 |  | likelihood_bridge.bernoulli_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_betabinom_loglikelihood |  |  | scifort_betabinom_loglikelihood_f64 |  | likelihood_bridge.betabinom_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_betabinom_loglikelihood_int |  |  | scifort_betabinom_loglikelihood_int_f64 |  | likelihood_bridge.betabinom_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_betabinom_nnlf |  |  | scifort_betabinom_nnlf_f64 |  | likelihood_bridge.betabinom_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_betabinom_nnlf_int |  |  | scifort_betabinom_nnlf_int_f64 |  | likelihood_bridge.betabinom_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_betanbinom_loglikelihood |  |  | scifort_betanbinom_loglikelihood_f64 |  | likelihood_bridge.betanbinom_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_betanbinom_loglikelihood_int |  |  | scifort_betanbinom_loglikelihood_int_f64 |  | likelihood_bridge.betanbinom_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_betanbinom_nnlf |  |  | scifort_betanbinom_nnlf_f64 |  | likelihood_bridge.betanbinom_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_betanbinom_nnlf_int |  |  | scifort_betanbinom_nnlf_int_f64 |  | likelihood_bridge.betanbinom_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_binomial_loglikelihood |  |  | scifort_binomial_loglikelihood_f64 |  | likelihood_bridge.binomial_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_binomial_loglikelihood_int |  |  | scifort_binomial_loglikelihood_int_f64 |  | likelihood_bridge.binomial_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_binomial_nnlf |  |  | scifort_binomial_nnlf_f64 |  | likelihood_bridge.binomial_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_binomial_nnlf_int |  |  | scifort_binomial_nnlf_int_f64 |  | likelihood_bridge.binomial_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_boltzmann_loglikelihood |  |  | scifort_boltzmann_loglikelihood_f64 |  | likelihood_bridge.boltzmann_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_boltzmann_loglikelihood_int |  |  | scifort_boltzmann_loglikelihood_int_f64 |  | likelihood_bridge.boltzmann_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_boltzmann_nnlf |  |  | scifort_boltzmann_nnlf_f64 |  | likelihood_bridge.boltzmann_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_boltzmann_nnlf_int |  |  | scifort_boltzmann_nnlf_int_f64 |  | likelihood_bridge.boltzmann_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_dlaplace_loglikelihood |  |  | scifort_dlaplace_loglikelihood_f64 |  | likelihood_bridge.dlaplace_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_dlaplace_loglikelihood_int |  |  | scifort_dlaplace_loglikelihood_int_f64 |  | likelihood_bridge.dlaplace_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_dlaplace_nnlf |  |  | scifort_dlaplace_nnlf_f64 |  | likelihood_bridge.dlaplace_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_dlaplace_nnlf_int |  |  | scifort_dlaplace_nnlf_int_f64 |  | likelihood_bridge.dlaplace_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_geometric_loglikelihood |  |  | scifort_geometric_loglikelihood_f64 |  | likelihood_bridge.geometric_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_geometric_loglikelihood_int |  |  | scifort_geometric_loglikelihood_int_f64 |  | likelihood_bridge.geometric_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_geometric_nnlf |  |  | scifort_geometric_nnlf_f64 |  | likelihood_bridge.geometric_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_geometric_nnlf_int |  |  | scifort_geometric_nnlf_int_f64 |  | likelihood_bridge.geometric_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_hypergeom_loglikelihood |  |  | scifort_hypergeom_loglikelihood_f64 |  | likelihood_bridge.hypergeom_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_hypergeom_loglikelihood_int |  |  | scifort_hypergeom_loglikelihood_int_f64 |  | likelihood_bridge.hypergeom_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_hypergeom_nnlf |  |  | scifort_hypergeom_nnlf_f64 |  | likelihood_bridge.hypergeom_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_hypergeom_nnlf_int |  |  | scifort_hypergeom_nnlf_int_f64 |  | likelihood_bridge.hypergeom_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_logser_loglikelihood |  |  | scifort_logser_loglikelihood_f64 |  | likelihood_bridge.logser_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_logser_loglikelihood_int |  |  | scifort_logser_loglikelihood_int_f64 |  | likelihood_bridge.logser_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_logser_nnlf |  |  | scifort_logser_nnlf_f64 |  | likelihood_bridge.logser_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_logser_nnlf_int |  |  | scifort_logser_nnlf_int_f64 |  | likelihood_bridge.logser_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_nchypergeom_fisher_loglikelihood |  |  | scifort_nchypergeom_fisher_loglikelihood_f64 |  | likelihood_bridge.nchypergeom_fisher_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_nchypergeom_fisher_loglikelihood_int |  |  | scifort_nchypergeom_fisher_loglikelihood_int_f64 |  | likelihood_bridge.nchypergeom_fisher_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_nchypergeom_fisher_nnlf |  |  | scifort_nchypergeom_fisher_nnlf_f64 |  | likelihood_bridge.nchypergeom_fisher_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_nchypergeom_fisher_nnlf_int |  |  | scifort_nchypergeom_fisher_nnlf_int_f64 |  | likelihood_bridge.nchypergeom_fisher_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_nchypergeom_wallenius_loglikelihood |  |  | scifort_nchypergeom_wallenius_loglikelihood_f64 |  | likelihood_bridge.nchypergeom_wallenius_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_nchypergeom_wallenius_loglikelihood_int |  |  | scifort_nchypergeom_wallenius_loglikelihood_int_f64 |  | likelihood_bridge.nchypergeom_wallenius_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_nchypergeom_wallenius_nnlf |  |  | scifort_nchypergeom_wallenius_nnlf_f64 |  | likelihood_bridge.nchypergeom_wallenius_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_nchypergeom_wallenius_nnlf_int |  |  | scifort_nchypergeom_wallenius_nnlf_int_f64 |  | likelihood_bridge.nchypergeom_wallenius_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_negative_binomial_loglikelihood |  |  | scifort_negative_binomial_loglikelihood_f64 |  | likelihood_bridge.negative_binomial_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_negative_binomial_loglikelihood_int |  |  | scifort_negative_binomial_loglikelihood_int_f64 |  | likelihood_bridge.negative_binomial_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_negative_binomial_nnlf |  |  | scifort_negative_binomial_nnlf_f64 |  | likelihood_bridge.negative_binomial_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_negative_binomial_nnlf_int |  |  | scifort_negative_binomial_nnlf_int_f64 |  | likelihood_bridge.negative_binomial_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_nhypergeom_loglikelihood |  |  | scifort_nhypergeom_loglikelihood_f64 |  | likelihood_bridge.nhypergeom_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_nhypergeom_loglikelihood_int |  |  | scifort_nhypergeom_loglikelihood_int_f64 |  | likelihood_bridge.nhypergeom_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_nhypergeom_nnlf |  |  | scifort_nhypergeom_nnlf_f64 |  | likelihood_bridge.nhypergeom_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_nhypergeom_nnlf_int |  |  | scifort_nhypergeom_nnlf_int_f64 |  | likelihood_bridge.nhypergeom_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_planck_loglikelihood |  |  | scifort_planck_loglikelihood_f64 |  | likelihood_bridge.planck_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_planck_loglikelihood_int |  |  | scifort_planck_loglikelihood_int_f64 |  | likelihood_bridge.planck_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_planck_nnlf |  |  | scifort_planck_nnlf_f64 |  | likelihood_bridge.planck_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_planck_nnlf_int |  |  | scifort_planck_nnlf_int_f64 |  | likelihood_bridge.planck_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_poisson_binom_loglikelihood |  |  | scifort_poisson_binom_loglikelihood_f64 |  | likelihood_bridge.poisson_binom_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_poisson_binom_loglikelihood_int |  |  | scifort_poisson_binom_loglikelihood_int_f64 |  | likelihood_bridge.poisson_binom_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_poisson_binom_nnlf |  |  | scifort_poisson_binom_nnlf_f64 |  | likelihood_bridge.poisson_binom_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_poisson_binom_nnlf_int |  |  | scifort_poisson_binom_nnlf_int_f64 |  | likelihood_bridge.poisson_binom_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_poisson_loglikelihood |  |  | scifort_poisson_loglikelihood_f64 |  | likelihood_bridge.poisson_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_poisson_loglikelihood_int |  |  | scifort_poisson_loglikelihood_int_f64 |  | likelihood_bridge.poisson_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_poisson_nnlf |  |  | scifort_poisson_nnlf_f64 |  | likelihood_bridge.poisson_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_poisson_nnlf_int |  |  | scifort_poisson_nnlf_int_f64 |  | likelihood_bridge.poisson_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_randint_loglikelihood |  |  | scifort_randint_loglikelihood_f64 |  | likelihood_bridge.randint_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_randint_loglikelihood_int |  |  | scifort_randint_loglikelihood_int_f64 |  | likelihood_bridge.randint_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_randint_nnlf |  |  | scifort_randint_nnlf_f64 |  | likelihood_bridge.randint_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_randint_nnlf_int |  |  | scifort_randint_nnlf_int_f64 |  | likelihood_bridge.randint_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_skellam_loglikelihood |  |  | scifort_skellam_loglikelihood_f64 |  | likelihood_bridge.skellam_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_skellam_loglikelihood_int |  |  | scifort_skellam_loglikelihood_int_f64 |  | likelihood_bridge.skellam_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_skellam_nnlf |  |  | scifort_skellam_nnlf_f64 |  | likelihood_bridge.skellam_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_skellam_nnlf_int |  |  | scifort_skellam_nnlf_int_f64 |  | likelihood_bridge.skellam_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_yulesimon_loglikelihood |  |  | scifort_yulesimon_loglikelihood_f64 |  | likelihood_bridge.yulesimon_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_yulesimon_loglikelihood_int |  |  | scifort_yulesimon_loglikelihood_int_f64 |  | likelihood_bridge.yulesimon_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_yulesimon_nnlf |  |  | scifort_yulesimon_nnlf_f64 |  | likelihood_bridge.yulesimon_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_yulesimon_nnlf_int |  |  | scifort_yulesimon_nnlf_int_f64 |  | likelihood_bridge.yulesimon_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_zipf_loglikelihood |  |  | scifort_zipf_loglikelihood_f64 |  | likelihood_bridge.zipf_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_zipf_loglikelihood_int |  |  | scifort_zipf_loglikelihood_int_f64 |  | likelihood_bridge.zipf_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_zipf_nnlf |  |  | scifort_zipf_nnlf_f64 |  | likelihood_bridge.zipf_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_zipf_nnlf_int |  |  | scifort_zipf_nnlf_int_f64 |  | likelihood_bridge.zipf_nnlf_int |
| scifort_discrete_likelihood_bridge | likelihood_zipfian_loglikelihood |  |  | scifort_zipfian_loglikelihood_f64 |  | likelihood_bridge.zipfian_loglikelihood |
| scifort_discrete_likelihood_bridge | likelihood_zipfian_loglikelihood_int |  |  | scifort_zipfian_loglikelihood_int_f64 |  | likelihood_bridge.zipfian_loglikelihood_int |
| scifort_discrete_likelihood_bridge | likelihood_zipfian_nnlf |  |  | scifort_zipfian_nnlf_f64 |  | likelihood_bridge.zipfian_nnlf |
| scifort_discrete_likelihood_bridge | likelihood_zipfian_nnlf_int |  |  | scifort_zipfian_nnlf_int_f64 |  | likelihood_bridge.zipfian_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_bernoulli_loglikelihood |  |  | scifort_bernoulli_loglikelihood_reduce_f64 |  | likelihood_nd.bernoulli_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_bernoulli_loglikelihood_int |  |  | scifort_bernoulli_loglikelihood_reduce_int_f64 |  | likelihood_nd.bernoulli_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_bernoulli_nnlf |  |  | scifort_bernoulli_nnlf_reduce_f64 |  | likelihood_nd.bernoulli_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_bernoulli_nnlf_int |  |  | scifort_bernoulli_nnlf_reduce_int_f64 |  | likelihood_nd.bernoulli_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_betabinom_loglikelihood |  |  | scifort_betabinom_loglikelihood_reduce_f64 |  | likelihood_nd.betabinom_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_betabinom_loglikelihood_int |  |  | scifort_betabinom_loglikelihood_reduce_int_f64 |  | likelihood_nd.betabinom_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_betabinom_nnlf |  |  | scifort_betabinom_nnlf_reduce_f64 |  | likelihood_nd.betabinom_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_betabinom_nnlf_int |  |  | scifort_betabinom_nnlf_reduce_int_f64 |  | likelihood_nd.betabinom_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_betanbinom_loglikelihood |  |  | scifort_betanbinom_loglikelihood_reduce_f64 |  | likelihood_nd.betanbinom_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_betanbinom_loglikelihood_int |  |  | scifort_betanbinom_loglikelihood_reduce_int_f64 |  | likelihood_nd.betanbinom_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_betanbinom_nnlf |  |  | scifort_betanbinom_nnlf_reduce_f64 |  | likelihood_nd.betanbinom_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_betanbinom_nnlf_int |  |  | scifort_betanbinom_nnlf_reduce_int_f64 |  | likelihood_nd.betanbinom_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_binomial_loglikelihood |  |  | scifort_binomial_loglikelihood_reduce_f64 |  | likelihood_nd.binomial_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_binomial_loglikelihood_int |  |  | scifort_binomial_loglikelihood_reduce_int_f64 |  | likelihood_nd.binomial_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_binomial_nnlf |  |  | scifort_binomial_nnlf_reduce_f64 |  | likelihood_nd.binomial_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_binomial_nnlf_int |  |  | scifort_binomial_nnlf_reduce_int_f64 |  | likelihood_nd.binomial_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_boltzmann_loglikelihood |  |  | scifort_boltzmann_loglikelihood_reduce_f64 |  | likelihood_nd.boltzmann_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_boltzmann_loglikelihood_int |  |  | scifort_boltzmann_loglikelihood_reduce_int_f64 |  | likelihood_nd.boltzmann_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_boltzmann_nnlf |  |  | scifort_boltzmann_nnlf_reduce_f64 |  | likelihood_nd.boltzmann_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_boltzmann_nnlf_int |  |  | scifort_boltzmann_nnlf_reduce_int_f64 |  | likelihood_nd.boltzmann_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_dlaplace_loglikelihood |  |  | scifort_dlaplace_loglikelihood_reduce_f64 |  | likelihood_nd.dlaplace_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_dlaplace_loglikelihood_int |  |  | scifort_dlaplace_loglikelihood_reduce_int_f64 |  | likelihood_nd.dlaplace_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_dlaplace_nnlf |  |  | scifort_dlaplace_nnlf_reduce_f64 |  | likelihood_nd.dlaplace_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_dlaplace_nnlf_int |  |  | scifort_dlaplace_nnlf_reduce_int_f64 |  | likelihood_nd.dlaplace_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_geometric_loglikelihood |  |  | scifort_geometric_loglikelihood_reduce_f64 |  | likelihood_nd.geometric_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_geometric_loglikelihood_int |  |  | scifort_geometric_loglikelihood_reduce_int_f64 |  | likelihood_nd.geometric_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_geometric_nnlf |  |  | scifort_geometric_nnlf_reduce_f64 |  | likelihood_nd.geometric_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_geometric_nnlf_int |  |  | scifort_geometric_nnlf_reduce_int_f64 |  | likelihood_nd.geometric_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_hypergeom_loglikelihood |  |  | scifort_hypergeom_loglikelihood_reduce_f64 |  | likelihood_nd.hypergeom_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_hypergeom_loglikelihood_int |  |  | scifort_hypergeom_loglikelihood_reduce_int_f64 |  | likelihood_nd.hypergeom_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_hypergeom_nnlf |  |  | scifort_hypergeom_nnlf_reduce_f64 |  | likelihood_nd.hypergeom_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_hypergeom_nnlf_int |  |  | scifort_hypergeom_nnlf_reduce_int_f64 |  | likelihood_nd.hypergeom_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_logser_loglikelihood |  |  | scifort_logser_loglikelihood_reduce_f64 |  | likelihood_nd.logser_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_logser_loglikelihood_int |  |  | scifort_logser_loglikelihood_reduce_int_f64 |  | likelihood_nd.logser_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_logser_nnlf |  |  | scifort_logser_nnlf_reduce_f64 |  | likelihood_nd.logser_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_logser_nnlf_int |  |  | scifort_logser_nnlf_reduce_int_f64 |  | likelihood_nd.logser_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_nchypergeom_fisher_loglikelihood |  |  | scifort_nchypergeom_fisher_loglikelihood_reduce_f64 |  | likelihood_nd.nchypergeom_fisher_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_nchypergeom_fisher_loglikelihood_int |  |  | scifort_nchypergeom_fisher_loglikelihood_reduce_int_f64 |  | likelihood_nd.nchypergeom_fisher_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_nchypergeom_fisher_nnlf |  |  | scifort_nchypergeom_fisher_nnlf_reduce_f64 |  | likelihood_nd.nchypergeom_fisher_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_nchypergeom_fisher_nnlf_int |  |  | scifort_nchypergeom_fisher_nnlf_reduce_int_f64 |  | likelihood_nd.nchypergeom_fisher_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_nchypergeom_wallenius_loglikelihood |  |  | scifort_nchypergeom_wallenius_loglikelihood_reduce_f64 |  | likelihood_nd.nchypergeom_wallenius_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_nchypergeom_wallenius_loglikelihood_int |  |  | scifort_nchypergeom_wallenius_loglikelihood_reduce_int_f64 |  | likelihood_nd.nchypergeom_wallenius_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_nchypergeom_wallenius_nnlf |  |  | scifort_nchypergeom_wallenius_nnlf_reduce_f64 |  | likelihood_nd.nchypergeom_wallenius_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_nchypergeom_wallenius_nnlf_int |  |  | scifort_nchypergeom_wallenius_nnlf_reduce_int_f64 |  | likelihood_nd.nchypergeom_wallenius_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_negative_binomial_loglikelihood |  |  | scifort_negative_binomial_loglikelihood_reduce_f64 |  | likelihood_nd.negative_binomial_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_negative_binomial_loglikelihood_int |  |  | scifort_negative_binomial_loglikelihood_reduce_int_f64 |  | likelihood_nd.negative_binomial_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_negative_binomial_nnlf |  |  | scifort_negative_binomial_nnlf_reduce_f64 |  | likelihood_nd.negative_binomial_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_negative_binomial_nnlf_int |  |  | scifort_negative_binomial_nnlf_reduce_int_f64 |  | likelihood_nd.negative_binomial_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_nhypergeom_loglikelihood |  |  | scifort_nhypergeom_loglikelihood_reduce_f64 |  | likelihood_nd.nhypergeom_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_nhypergeom_loglikelihood_int |  |  | scifort_nhypergeom_loglikelihood_reduce_int_f64 |  | likelihood_nd.nhypergeom_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_nhypergeom_nnlf |  |  | scifort_nhypergeom_nnlf_reduce_f64 |  | likelihood_nd.nhypergeom_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_nhypergeom_nnlf_int |  |  | scifort_nhypergeom_nnlf_reduce_int_f64 |  | likelihood_nd.nhypergeom_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_planck_loglikelihood |  |  | scifort_planck_loglikelihood_reduce_f64 |  | likelihood_nd.planck_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_planck_loglikelihood_int |  |  | scifort_planck_loglikelihood_reduce_int_f64 |  | likelihood_nd.planck_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_planck_nnlf |  |  | scifort_planck_nnlf_reduce_f64 |  | likelihood_nd.planck_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_planck_nnlf_int |  |  | scifort_planck_nnlf_reduce_int_f64 |  | likelihood_nd.planck_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_poisson_binom_loglikelihood |  |  | scifort_poisson_binom_loglikelihood_reduce_f64 |  | likelihood_nd.poisson_binom_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_poisson_binom_loglikelihood_int |  |  | scifort_poisson_binom_loglikelihood_reduce_int_f64 |  | likelihood_nd.poisson_binom_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_poisson_binom_nnlf |  |  | scifort_poisson_binom_nnlf_reduce_f64 |  | likelihood_nd.poisson_binom_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_poisson_binom_nnlf_int |  |  | scifort_poisson_binom_nnlf_reduce_int_f64 |  | likelihood_nd.poisson_binom_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_poisson_loglikelihood |  |  | scifort_poisson_loglikelihood_reduce_f64 |  | likelihood_nd.poisson_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_poisson_loglikelihood_int |  |  | scifort_poisson_loglikelihood_reduce_int_f64 |  | likelihood_nd.poisson_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_poisson_nnlf |  |  | scifort_poisson_nnlf_reduce_f64 |  | likelihood_nd.poisson_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_poisson_nnlf_int |  |  | scifort_poisson_nnlf_reduce_int_f64 |  | likelihood_nd.poisson_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_randint_loglikelihood |  |  | scifort_randint_loglikelihood_reduce_f64 |  | likelihood_nd.randint_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_randint_loglikelihood_int |  |  | scifort_randint_loglikelihood_reduce_int_f64 |  | likelihood_nd.randint_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_randint_nnlf |  |  | scifort_randint_nnlf_reduce_f64 |  | likelihood_nd.randint_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_randint_nnlf_int |  |  | scifort_randint_nnlf_reduce_int_f64 |  | likelihood_nd.randint_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_skellam_loglikelihood |  |  | scifort_skellam_loglikelihood_reduce_f64 |  | likelihood_nd.skellam_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_skellam_loglikelihood_int |  |  | scifort_skellam_loglikelihood_reduce_int_f64 |  | likelihood_nd.skellam_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_skellam_nnlf |  |  | scifort_skellam_nnlf_reduce_f64 |  | likelihood_nd.skellam_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_skellam_nnlf_int |  |  | scifort_skellam_nnlf_reduce_int_f64 |  | likelihood_nd.skellam_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_yulesimon_loglikelihood |  |  | scifort_yulesimon_loglikelihood_reduce_f64 |  | likelihood_nd.yulesimon_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_yulesimon_loglikelihood_int |  |  | scifort_yulesimon_loglikelihood_reduce_int_f64 |  | likelihood_nd.yulesimon_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_yulesimon_nnlf |  |  | scifort_yulesimon_nnlf_reduce_f64 |  | likelihood_nd.yulesimon_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_yulesimon_nnlf_int |  |  | scifort_yulesimon_nnlf_reduce_int_f64 |  | likelihood_nd.yulesimon_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_zipf_loglikelihood |  |  | scifort_zipf_loglikelihood_reduce_f64 |  | likelihood_nd.zipf_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_zipf_loglikelihood_int |  |  | scifort_zipf_loglikelihood_reduce_int_f64 |  | likelihood_nd.zipf_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_zipf_nnlf |  |  | scifort_zipf_nnlf_reduce_f64 |  | likelihood_nd.zipf_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_zipf_nnlf_int |  |  | scifort_zipf_nnlf_reduce_int_f64 |  | likelihood_nd.zipf_nnlf_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_zipfian_loglikelihood |  |  | scifort_zipfian_loglikelihood_reduce_f64 |  | likelihood_nd.zipfian_loglikelihood |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_zipfian_loglikelihood_int |  |  | scifort_zipfian_loglikelihood_reduce_int_f64 |  | likelihood_nd.zipfian_loglikelihood_int |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_zipfian_nnlf |  |  | scifort_zipfian_nnlf_reduce_f64 |  | likelihood_nd.zipfian_nnlf |
| scifort_discrete_likelihood_nd_bridge | likelihood_nd_zipfian_nnlf_int |  |  | scifort_zipfian_nnlf_reduce_int_f64 |  | likelihood_nd.zipfian_nnlf_int |
| scifort_distribution_batch_bridge | normal_inverse_gamma_logpdf |  |  | scifort_normal_inverse_gamma_logpdf_batch_f64 |  | distribution_batch.normal_inverse_gamma_logpdf |
| scifort_distribution_batch_bridge | normal_inverse_gamma_pdf |  |  | scifort_normal_inverse_gamma_pdf_batch_f64 |  | distribution_batch.normal_inverse_gamma_pdf |
| scifort_distribution_batch_bridge | normal_inverse_gamma_rvs |  |  | scifort_normal_inverse_gamma_rvs_batch_f64 |  | distribution_batch.normal_inverse_gamma_rvs |
| scifort_distribution_batch_bridge | poisson_binom_cdf |  |  | scifort_poisson_binom_cdf_batch_f64 |  | distribution_batch.poisson_binom_cdf |
| scifort_distribution_batch_bridge | poisson_binom_isf |  |  | scifort_poisson_binom_isf_batch_f64 |  | distribution_batch.poisson_binom_isf |
| scifort_distribution_batch_bridge | poisson_binom_logcdf |  |  | scifort_poisson_binom_logcdf_batch_f64 |  | distribution_batch.poisson_binom_logcdf |
| scifort_distribution_batch_bridge | poisson_binom_logpmf |  |  | scifort_poisson_binom_logpmf_batch_f64 |  | distribution_batch.poisson_binom_logpmf |
| scifort_distribution_batch_bridge | poisson_binom_logpmf_derivative_p |  |  | scifort_poisson_binom_logpmf_derivative_p_batch_f64 |  | distribution_batch.poisson_binom_logpmf_derivative_p |
| scifort_distribution_batch_bridge | poisson_binom_logsf |  |  | scifort_poisson_binom_logsf_batch_f64 |  | distribution_batch.poisson_binom_logsf |
| scifort_distribution_batch_bridge | poisson_binom_pmf |  |  | scifort_poisson_binom_pmf_batch_f64 |  | distribution_batch.poisson_binom_pmf |
| scifort_distribution_batch_bridge | poisson_binom_ppf |  |  | scifort_poisson_binom_ppf_batch_f64 |  | distribution_batch.poisson_binom_ppf |
| scifort_distribution_batch_bridge | poisson_binom_sf |  |  | scifort_poisson_binom_sf_batch_f64 |  | distribution_batch.poisson_binom_sf |
| scifort_distribution_special_bridge | special_bdtr | scifort_bdtr_f64 | scifort_bdtr_vec_f64 |  | scifort_bdtr_elementwise_f64 | special.bdtr |
| scifort_distribution_special_bridge | special_bdtrc | scifort_bdtrc_f64 | scifort_bdtrc_vec_f64 |  | scifort_bdtrc_elementwise_f64 | special.bdtrc |
| scifort_distribution_special_bridge | special_bdtri | scifort_bdtri_f64 | scifort_bdtri_vec_f64 |  | scifort_bdtri_elementwise_f64 | special.bdtri |
| scifort_distribution_special_bridge | special_bdtrik | scifort_bdtrik_f64 | scifort_bdtrik_vec_f64 |  | scifort_bdtrik_elementwise_f64 | special.bdtrik |
| scifort_distribution_special_bridge | special_bdtrin | scifort_bdtrin_f64 | scifort_bdtrin_vec_f64 |  | scifort_bdtrin_elementwise_f64 | special.bdtrin |
| scifort_distribution_special_bridge | special_besseli_ratio | scifort_besseli_ratio_f64 | scifort_besseli_ratio_vec_f64 |  | scifort_besseli_ratio_elementwise_f64 | special.besseli_ratio |
| scifort_distribution_special_bridge | special_besselk_log_derivative_x | scifort_besselk_log_derivative_x_f64 | scifort_besselk_log_derivative_x_vec_f64 |  | scifort_besselk_log_derivative_x_elementwise_f64 | special.besselk_log_derivative_x |
| scifort_distribution_special_bridge | special_beta | scifort_beta_f64 | scifort_beta_vec_f64 |  | scifort_beta_elementwise_f64 | special.beta |
| scifort_distribution_special_bridge | special_betainc | scifort_betainc_f64 | scifort_betainc_vec_f64 |  | scifort_betainc_elementwise_f64 | special.betainc |
| scifort_distribution_special_bridge | special_betaincc | scifort_betaincc_f64 | scifort_betaincc_vec_f64 |  | scifort_betaincc_elementwise_f64 | special.betaincc |
| scifort_distribution_special_bridge | special_betainccinv | scifort_betainccinv_f64 | scifort_betainccinv_vec_f64 |  | scifort_betainccinv_elementwise_f64 | special.betainccinv |
| scifort_distribution_special_bridge | special_betaincinv | scifort_betaincinv_f64 | scifort_betaincinv_vec_f64 |  | scifort_betaincinv_elementwise_f64 | special.betaincinv |
| scifort_distribution_special_bridge | special_betaln | scifort_betaln_f64 | scifort_betaln_vec_f64 |  | scifort_betaln_elementwise_f64 | special.betaln |
| scifort_distribution_special_bridge | special_binom | scifort_binom_f64 | scifort_binom_vec_f64 |  | scifort_binom_elementwise_f64 | special.binom |
| scifort_distribution_special_bridge | special_boxcox | scifort_boxcox_f64 | scifort_boxcox_vec_f64 |  | scifort_boxcox_elementwise_f64 | special.boxcox |
| scifort_distribution_special_bridge | special_boxcox1p | scifort_boxcox1p_f64 | scifort_boxcox1p_vec_f64 |  | scifort_boxcox1p_elementwise_f64 | special.boxcox1p |
| scifort_distribution_special_bridge | special_btdtria | scifort_btdtria_f64 | scifort_btdtria_vec_f64 |  | scifort_btdtria_elementwise_f64 | special.btdtria |
| scifort_distribution_special_bridge | special_btdtrib | scifort_btdtrib_f64 | scifort_btdtrib_vec_f64 |  | scifort_btdtrib_elementwise_f64 | special.btdtrib |
| scifort_distribution_special_bridge | special_chdtr | scifort_chdtr_f64 | scifort_chdtr_vec_f64 |  | scifort_chdtr_elementwise_f64 | special.chdtr |
| scifort_distribution_special_bridge | special_chdtrc | scifort_chdtrc_f64 | scifort_chdtrc_vec_f64 |  | scifort_chdtrc_elementwise_f64 | special.chdtrc |
| scifort_distribution_special_bridge | special_chdtri | scifort_chdtri_f64 | scifort_chdtri_vec_f64 |  | scifort_chdtri_elementwise_f64 | special.chdtri |
| scifort_distribution_special_bridge | special_chdtriv | scifort_chdtriv_f64 | scifort_chdtriv_vec_f64 |  | scifort_chdtriv_elementwise_f64 | special.chdtriv |
| scifort_distribution_special_bridge | special_chndtr | scifort_chndtr_f64 | scifort_chndtr_vec_f64 |  | scifort_chndtr_elementwise_f64 | special.chndtr |
| scifort_distribution_special_bridge | special_chndtridf | scifort_chndtridf_f64 | scifort_chndtridf_vec_f64 |  | scifort_chndtridf_elementwise_f64 | special.chndtridf |
| scifort_distribution_special_bridge | special_chndtrinc | scifort_chndtrinc_f64 | scifort_chndtrinc_vec_f64 |  | scifort_chndtrinc_elementwise_f64 | special.chndtrinc |
| scifort_distribution_special_bridge | special_chndtrix | scifort_chndtrix_f64 | scifort_chndtrix_vec_f64 |  | scifort_chndtrix_elementwise_f64 | special.chndtrix |
| scifort_distribution_special_bridge | special_comb | scifort_comb_f64 | scifort_comb_vec_f64 |  | scifort_comb_elementwise_f64 | special.comb |
| scifort_distribution_special_bridge | special_dawsn | scifort_dawsn_f64 | scifort_dawsn_vec_f64 |  | scifort_dawsn_elementwise_f64 | special.dawsn |
| scifort_distribution_special_bridge | special_digamma | scifort_digamma_f64 | scifort_digamma_vec_f64 |  | scifort_digamma_elementwise_f64 | special.digamma |
| scifort_distribution_special_bridge | special_entr | scifort_entr_f64 | scifort_entr_vec_f64 |  | scifort_entr_elementwise_f64 | special.entr |
| scifort_distribution_special_bridge | special_erf | scifort_erf_f64 | scifort_erf_vec_f64 |  | scifort_erf_elementwise_f64 | special.erf |
| scifort_distribution_special_bridge | special_erfc | scifort_erfc_f64 | scifort_erfc_vec_f64 |  | scifort_erfc_elementwise_f64 | special.erfc |
| scifort_distribution_special_bridge | special_erfcinv | scifort_erfcinv_f64 | scifort_erfcinv_vec_f64 |  | scifort_erfcinv_elementwise_f64 | special.erfcinv |
| scifort_distribution_special_bridge | special_erfcx | scifort_erfcx_f64 | scifort_erfcx_vec_f64 |  | scifort_erfcx_elementwise_f64 | special.erfcx |
| scifort_distribution_special_bridge | special_erfi | scifort_erfi_f64 | scifort_erfi_vec_f64 |  | scifort_erfi_elementwise_f64 | special.erfi |
| scifort_distribution_special_bridge | special_erfinv | scifort_erfinv_f64 | scifort_erfinv_vec_f64 |  | scifort_erfinv_elementwise_f64 | special.erfinv |
| scifort_distribution_special_bridge | special_exp1 | scifort_exp1_f64 | scifort_exp1_vec_f64 |  | scifort_exp1_elementwise_f64 | special.exp1 |
| scifort_distribution_special_bridge | special_expi | scifort_expi_f64 | scifort_expi_vec_f64 |  | scifort_expi_elementwise_f64 | special.expi |
| scifort_distribution_special_bridge | special_expit | scifort_expit_f64 | scifort_expit_vec_f64 |  | scifort_expit_elementwise_f64 | special.expit |
| scifort_distribution_special_bridge | special_expm1 | scifort_expm1_f64 | scifort_expm1_vec_f64 |  | scifort_expm1_elementwise_f64 | special.expm1 |
| scifort_distribution_special_bridge | special_expn | scifort_expn_f64 | scifort_expn_vec_f64 |  | scifort_expn_elementwise_f64 | special.expn |
| scifort_distribution_special_bridge | special_exprel | scifort_exprel_f64 | scifort_exprel_vec_f64 |  | scifort_exprel_elementwise_f64 | special.exprel |
| scifort_distribution_special_bridge | special_factorial | scifort_factorial_f64 | scifort_factorial_vec_f64 |  | scifort_factorial_elementwise_f64 | special.factorial |
| scifort_distribution_special_bridge | special_factorial2 | scifort_factorial2_f64 | scifort_factorial2_vec_f64 |  | scifort_factorial2_elementwise_f64 | special.factorial2 |
| scifort_distribution_special_bridge | special_factorialk | scifort_factorialk_f64 | scifort_factorialk_vec_f64 |  | scifort_factorialk_elementwise_f64 | special.factorialk |
| scifort_distribution_special_bridge | special_fdtr | scifort_fdtr_f64 | scifort_fdtr_vec_f64 |  | scifort_fdtr_elementwise_f64 | special.fdtr |
| scifort_distribution_special_bridge | special_fdtrc | scifort_fdtrc_f64 | scifort_fdtrc_vec_f64 |  | scifort_fdtrc_elementwise_f64 | special.fdtrc |
| scifort_distribution_special_bridge | special_fdtri | scifort_fdtri_f64 | scifort_fdtri_vec_f64 |  | scifort_fdtri_elementwise_f64 | special.fdtri |
| scifort_distribution_special_bridge | special_fdtridfd | scifort_fdtridfd_f64 | scifort_fdtridfd_vec_f64 |  | scifort_fdtridfd_elementwise_f64 | special.fdtridfd |
| scifort_distribution_special_bridge | special_gamma | scifort_gamma_f64 | scifort_gamma_vec_f64 |  | scifort_gamma_elementwise_f64 | special.gamma |
| scifort_distribution_special_bridge | special_gammainc | scifort_gammainc_f64 | scifort_gammainc_vec_f64 |  | scifort_gammainc_elementwise_f64 | special.gammainc |
| scifort_distribution_special_bridge | special_gammaincc | scifort_gammaincc_f64 | scifort_gammaincc_vec_f64 |  | scifort_gammaincc_elementwise_f64 | special.gammaincc |
| scifort_distribution_special_bridge | special_gammainccinv | scifort_gammainccinv_f64 | scifort_gammainccinv_vec_f64 |  | scifort_gammainccinv_elementwise_f64 | special.gammainccinv |
| scifort_distribution_special_bridge | special_gammaincinv | scifort_gammaincinv_f64 | scifort_gammaincinv_vec_f64 |  | scifort_gammaincinv_elementwise_f64 | special.gammaincinv |
| scifort_distribution_special_bridge | special_gammaln | scifort_gammaln_f64 | scifort_gammaln_vec_f64 |  | scifort_gammaln_elementwise_f64 | special.gammaln |
| scifort_distribution_special_bridge | special_gammasgn | scifort_gammasgn_f64 | scifort_gammasgn_vec_f64 |  | scifort_gammasgn_elementwise_f64 | special.gammasgn |
| scifort_distribution_special_bridge | special_gdtr | scifort_gdtr_f64 | scifort_gdtr_vec_f64 |  | scifort_gdtr_elementwise_f64 | special.gdtr |
| scifort_distribution_special_bridge | special_gdtrc | scifort_gdtrc_f64 | scifort_gdtrc_vec_f64 |  | scifort_gdtrc_elementwise_f64 | special.gdtrc |
| scifort_distribution_special_bridge | special_gdtria | scifort_gdtria_f64 | scifort_gdtria_vec_f64 |  | scifort_gdtria_elementwise_f64 | special.gdtria |
| scifort_distribution_special_bridge | special_gdtrib | scifort_gdtrib_f64 | scifort_gdtrib_vec_f64 |  | scifort_gdtrib_elementwise_f64 | special.gdtrib |
| scifort_distribution_special_bridge | special_gdtrix | scifort_gdtrix_f64 | scifort_gdtrix_vec_f64 |  | scifort_gdtrix_elementwise_f64 | special.gdtrix |
| scifort_distribution_special_bridge | special_hurwitz_zeta | scifort_hurwitz_zeta_f64 | scifort_hurwitz_zeta_vec_f64 |  | scifort_hurwitz_zeta_elementwise_f64 | special.hurwitz_zeta |
| scifort_distribution_special_bridge | special_hurwitz_zeta_derivative | scifort_hurwitz_zeta_derivative_f64 | scifort_hurwitz_zeta_derivative_vec_f64 |  | scifort_hurwitz_zeta_derivative_elementwise_f64 | special.hurwitz_zeta_derivative |
| scifort_distribution_special_bridge | special_hyp0f1 | scifort_hyp0f1_f64 | scifort_hyp0f1_vec_f64 |  | scifort_hyp0f1_elementwise_f64 | special.hyp0f1 |
| scifort_distribution_special_bridge | special_hyp1f1 | scifort_hyp1f1_f64 | scifort_hyp1f1_vec_f64 |  | scifort_hyp1f1_elementwise_f64 | special.hyp1f1 |
| scifort_distribution_special_bridge | special_hyp2f1 | scifort_hyp2f1_f64 | scifort_hyp2f1_vec_f64 |  | scifort_hyp2f1_elementwise_f64 | special.hyp2f1 |
| scifort_distribution_special_bridge | special_hyperu | scifort_hyperu_f64 | scifort_hyperu_vec_f64 |  | scifort_hyperu_elementwise_f64 | special.hyperu |
| scifort_distribution_special_bridge | special_i0 | scifort_i0_f64 | scifort_i0_vec_f64 |  | scifort_i0_elementwise_f64 | special.i0 |
| scifort_distribution_special_bridge | special_i0e | scifort_i0e_f64 | scifort_i0e_vec_f64 |  | scifort_i0e_elementwise_f64 | special.i0e |
| scifort_distribution_special_bridge | special_i1 | scifort_i1_f64 | scifort_i1_vec_f64 |  | scifort_i1_elementwise_f64 | special.i1 |
| scifort_distribution_special_bridge | special_i1e | scifort_i1e_f64 | scifort_i1e_vec_f64 |  | scifort_i1e_elementwise_f64 | special.i1e |
| scifort_distribution_special_bridge | special_inv_boxcox | scifort_inv_boxcox_f64 | scifort_inv_boxcox_vec_f64 |  | scifort_inv_boxcox_elementwise_f64 | special.inv_boxcox |
| scifort_distribution_special_bridge | special_inv_boxcox1p | scifort_inv_boxcox1p_f64 | scifort_inv_boxcox1p_vec_f64 |  | scifort_inv_boxcox1p_elementwise_f64 | special.inv_boxcox1p |
| scifort_distribution_special_bridge | special_iv | scifort_iv_f64 | scifort_iv_vec_f64 |  | scifort_iv_elementwise_f64 | special.iv |
| scifort_distribution_special_bridge | special_ive | scifort_ive_f64 | scifort_ive_vec_f64 |  | scifort_ive_elementwise_f64 | special.ive |
| scifort_distribution_special_bridge | special_j0 | scifort_j0_f64 | scifort_j0_vec_f64 |  | scifort_j0_elementwise_f64 | special.j0 |
| scifort_distribution_special_bridge | special_j1 | scifort_j1_f64 | scifort_j1_vec_f64 |  | scifort_j1_elementwise_f64 | special.j1 |
| scifort_distribution_special_bridge | special_k0 | scifort_k0_f64 | scifort_k0_vec_f64 |  | scifort_k0_elementwise_f64 | special.k0 |
| scifort_distribution_special_bridge | special_k0e | scifort_k0e_f64 | scifort_k0e_vec_f64 |  | scifort_k0e_elementwise_f64 | special.k0e |
| scifort_distribution_special_bridge | special_k1 | scifort_k1_f64 | scifort_k1_vec_f64 |  | scifort_k1_elementwise_f64 | special.k1 |
| scifort_distribution_special_bridge | special_k1e | scifort_k1e_f64 | scifort_k1e_vec_f64 |  | scifort_k1e_elementwise_f64 | special.k1e |
| scifort_distribution_special_bridge | special_kl_div | scifort_kl_div_f64 | scifort_kl_div_vec_f64 |  | scifort_kl_div_elementwise_f64 | special.kl_div |
| scifort_distribution_special_bridge | special_kn | scifort_kn_f64 | scifort_kn_vec_f64 |  | scifort_kn_elementwise_f64 | special.kn |
| scifort_distribution_special_bridge | special_kv | scifort_kv_f64 | scifort_kv_vec_f64 |  | scifort_kv_elementwise_f64 | special.kv |
| scifort_distribution_special_bridge | special_kve | scifort_kve_f64 | scifort_kve_vec_f64 |  | scifort_kve_elementwise_f64 | special.kve |
| scifort_distribution_special_bridge | special_log1p | scifort_log1p_f64 | scifort_log1p_vec_f64 |  | scifort_log1p_elementwise_f64 | special.log1p |
| scifort_distribution_special_bridge | special_log_besseli_scaled | scifort_log_besseli_scaled_f64 | scifort_log_besseli_scaled_vec_f64 |  | scifort_log_besseli_scaled_elementwise_f64 | special.log_besseli_scaled |
| scifort_distribution_special_bridge | special_log_besselk | scifort_log_besselk_f64 | scifort_log_besselk_vec_f64 |  | scifort_log_besselk_elementwise_f64 | special.log_besselk |
| scifort_distribution_special_bridge | special_log_besselk_order_derivative | scifort_log_besselk_order_derivative_f64 | scifort_log_besselk_order_derivative_vec_f64 |  | scifort_log_besselk_order_derivative_elementwise_f64 | special.log_besselk_order_derivative |
| scifort_distribution_special_bridge | special_log_besselk_scaled | scifort_log_besselk_scaled_f64 | scifort_log_besselk_scaled_vec_f64 |  | scifort_log_besselk_scaled_elementwise_f64 | special.log_besselk_scaled |
| scifort_distribution_special_bridge | special_log_expit | scifort_log_expit_f64 | scifort_log_expit_vec_f64 |  | scifort_log_expit_elementwise_f64 | special.log_expit |
| scifort_distribution_special_bridge | special_log_gammainc | scifort_log_gammainc_f64 | scifort_log_gammainc_vec_f64 |  | scifort_log_gammainc_elementwise_f64 | special.log_gammainc |
| scifort_distribution_special_bridge | special_log_gammaincc | scifort_log_gammaincc_f64 | scifort_log_gammaincc_vec_f64 |  | scifort_log_gammaincc_elementwise_f64 | special.log_gammaincc |
| scifort_distribution_special_bridge | special_log_ndtr | scifort_log_ndtr_f64 | scifort_log_ndtr_vec_f64 |  | scifort_log_ndtr_elementwise_f64 | special.log_ndtr |
| scifort_distribution_special_bridge | special_loggamma | scifort_loggamma_f64 | scifort_loggamma_vec_f64 |  | scifort_loggamma_elementwise_f64 | special.loggamma |
| scifort_distribution_special_bridge | special_logit | scifort_logit_f64 | scifort_logit_vec_f64 |  | scifort_logit_elementwise_f64 | special.logit |
| scifort_distribution_special_bridge | special_multigammaln | scifort_multigammaln_f64 | scifort_multigammaln_vec_f64 |  | scifort_multigammaln_elementwise_f64 | special.multigammaln |
| scifort_distribution_special_bridge | special_nbdtr | scifort_nbdtr_f64 | scifort_nbdtr_vec_f64 |  | scifort_nbdtr_elementwise_f64 | special.nbdtr |
| scifort_distribution_special_bridge | special_nbdtrc | scifort_nbdtrc_f64 | scifort_nbdtrc_vec_f64 |  | scifort_nbdtrc_elementwise_f64 | special.nbdtrc |
| scifort_distribution_special_bridge | special_nbdtri | scifort_nbdtri_f64 | scifort_nbdtri_vec_f64 |  | scifort_nbdtri_elementwise_f64 | special.nbdtri |
| scifort_distribution_special_bridge | special_nbdtrik | scifort_nbdtrik_f64 | scifort_nbdtrik_vec_f64 |  | scifort_nbdtrik_elementwise_f64 | special.nbdtrik |
| scifort_distribution_special_bridge | special_nbdtrin | scifort_nbdtrin_f64 | scifort_nbdtrin_vec_f64 |  | scifort_nbdtrin_elementwise_f64 | special.nbdtrin |
| scifort_distribution_special_bridge | special_ncfdtr | scifort_ncfdtr_f64 | scifort_ncfdtr_vec_f64 |  | scifort_ncfdtr_elementwise_f64 | special.ncfdtr |
| scifort_distribution_special_bridge | special_ncfdtri | scifort_ncfdtri_f64 | scifort_ncfdtri_vec_f64 |  | scifort_ncfdtri_elementwise_f64 | special.ncfdtri |
| scifort_distribution_special_bridge | special_ncfdtridfd | scifort_ncfdtridfd_f64 | scifort_ncfdtridfd_vec_f64 |  | scifort_ncfdtridfd_elementwise_f64 | special.ncfdtridfd |
| scifort_distribution_special_bridge | special_ncfdtridfn | scifort_ncfdtridfn_f64 | scifort_ncfdtridfn_vec_f64 |  | scifort_ncfdtridfn_elementwise_f64 | special.ncfdtridfn |
| scifort_distribution_special_bridge | special_ncfdtrinc | scifort_ncfdtrinc_f64 | scifort_ncfdtrinc_vec_f64 |  | scifort_ncfdtrinc_elementwise_f64 | special.ncfdtrinc |
| scifort_distribution_special_bridge | special_nctdtr | scifort_nctdtr_f64 | scifort_nctdtr_vec_f64 |  | scifort_nctdtr_elementwise_f64 | special.nctdtr |
| scifort_distribution_special_bridge | special_nctdtridf | scifort_nctdtridf_f64 | scifort_nctdtridf_vec_f64 |  | scifort_nctdtridf_elementwise_f64 | special.nctdtridf |
| scifort_distribution_special_bridge | special_nctdtrinc | scifort_nctdtrinc_f64 | scifort_nctdtrinc_vec_f64 |  | scifort_nctdtrinc_elementwise_f64 | special.nctdtrinc |
| scifort_distribution_special_bridge | special_nctdtrit | scifort_nctdtrit_f64 | scifort_nctdtrit_vec_f64 |  | scifort_nctdtrit_elementwise_f64 | special.nctdtrit |
| scifort_distribution_special_bridge | special_ndtr | scifort_ndtr_f64 | scifort_ndtr_vec_f64 |  | scifort_ndtr_elementwise_f64 | special.ndtr |
| scifort_distribution_special_bridge | special_ndtri | scifort_ndtri_f64 | scifort_ndtri_vec_f64 |  | scifort_ndtri_elementwise_f64 | special.ndtri |
| scifort_distribution_special_bridge | special_ndtri_exp | scifort_ndtri_exp_f64 | scifort_ndtri_exp_vec_f64 |  | scifort_ndtri_exp_elementwise_f64 | special.ndtri_exp |
| scifort_distribution_special_bridge | special_nrdtrimn | scifort_nrdtrimn_f64 | scifort_nrdtrimn_vec_f64 |  | scifort_nrdtrimn_elementwise_f64 | special.nrdtrimn |
| scifort_distribution_special_bridge | special_nrdtrisd | scifort_nrdtrisd_f64 | scifort_nrdtrisd_vec_f64 |  | scifort_nrdtrisd_elementwise_f64 | special.nrdtrisd |
| scifort_distribution_special_bridge | special_owens_t | scifort_owens_t_f64 | scifort_owens_t_vec_f64 |  | scifort_owens_t_elementwise_f64 | special.owens_t |
| scifort_distribution_special_bridge | special_pdtr | scifort_pdtr_f64 | scifort_pdtr_vec_f64 |  | scifort_pdtr_elementwise_f64 | special.pdtr |
| scifort_distribution_special_bridge | special_pdtrc | scifort_pdtrc_f64 | scifort_pdtrc_vec_f64 |  | scifort_pdtrc_elementwise_f64 | special.pdtrc |
| scifort_distribution_special_bridge | special_pdtri | scifort_pdtri_f64 | scifort_pdtri_vec_f64 |  | scifort_pdtri_elementwise_f64 | special.pdtri |
| scifort_distribution_special_bridge | special_pdtrik | scifort_pdtrik_f64 | scifort_pdtrik_vec_f64 |  | scifort_pdtrik_elementwise_f64 | special.pdtrik |
| scifort_distribution_special_bridge | special_perm | scifort_perm_f64 | scifort_perm_vec_f64 |  | scifort_perm_elementwise_f64 | special.perm |
| scifort_distribution_special_bridge | special_poch | scifort_poch_f64 | scifort_poch_vec_f64 |  | scifort_poch_elementwise_f64 | special.poch |
| scifort_distribution_special_bridge | special_polygamma | scifort_polygamma_f64 | scifort_polygamma_vec_f64 |  | scifort_polygamma_elementwise_f64 | special.polygamma |
| scifort_distribution_special_bridge | special_powm1 | scifort_powm1_f64 | scifort_powm1_vec_f64 |  | scifort_powm1_elementwise_f64 | special.powm1 |
| scifort_distribution_special_bridge | special_psi | scifort_psi_f64 | scifort_psi_vec_f64 |  | scifort_psi_elementwise_f64 | special.psi |
| scifort_distribution_special_bridge | special_rel_entr | scifort_rel_entr_f64 | scifort_rel_entr_vec_f64 |  | scifort_rel_entr_elementwise_f64 | special.rel_entr |
| scifort_distribution_special_bridge | special_rgamma | scifort_rgamma_f64 | scifort_rgamma_vec_f64 |  | scifort_rgamma_elementwise_f64 | special.rgamma |
| scifort_distribution_special_bridge | special_riemann_zeta | scifort_riemann_zeta_f64 | scifort_riemann_zeta_vec_f64 |  | scifort_riemann_zeta_elementwise_f64 | special.riemann_zeta |
| scifort_distribution_special_bridge | special_softplus | scifort_softplus_f64 | scifort_softplus_vec_f64 |  | scifort_softplus_elementwise_f64 | special.softplus |
| scifort_distribution_special_bridge | special_stdtr | scifort_stdtr_f64 | scifort_stdtr_vec_f64 |  | scifort_stdtr_elementwise_f64 | special.stdtr |
| scifort_distribution_special_bridge | special_stdtridf | scifort_stdtridf_f64 | scifort_stdtridf_vec_f64 |  | scifort_stdtridf_elementwise_f64 | special.stdtridf |
| scifort_distribution_special_bridge | special_stdtrit | scifort_stdtrit_f64 | scifort_stdtrit_vec_f64 |  | scifort_stdtrit_elementwise_f64 | special.stdtrit |
| scifort_distribution_special_bridge | special_xlog1py | scifort_xlog1py_f64 | scifort_xlog1py_vec_f64 |  | scifort_xlog1py_elementwise_f64 | special.xlog1py |
| scifort_distribution_special_bridge | special_xlogy | scifort_xlogy_f64 | scifort_xlogy_vec_f64 |  | scifort_xlogy_elementwise_f64 | special.xlogy |
| scifort_distribution_special_bridge | special_y0 | scifort_y0_f64 | scifort_y0_vec_f64 |  | scifort_y0_elementwise_f64 | special.y0 |
| scifort_distribution_special_bridge | special_y1 | scifort_y1_f64 | scifort_y1_vec_f64 |  | scifort_y1_elementwise_f64 | special.y1 |
| scifort_distribution_special_bridge | special_yn | scifort_yn_f64 | scifort_yn_vec_f64 |  | scifort_yn_elementwise_f64 | special.yn |
| scifort_distribution_special_bridge | special_zeta | scifort_zeta_f64 | scifort_zeta_vec_f64 |  | scifort_zeta_elementwise_f64 | special.zeta |
| scifort_distribution_special_bridge | special_zetac | scifort_zetac_f64 | scifort_zetac_vec_f64 |  | scifort_zetac_elementwise_f64 | special.zetac |
| scifort_dlaplace_probability_bridge | dlaplace_cdf | scifort_dlaplace_cdf_f64 | scifort_dlaplace_cdf_vec_f64 |  | scifort_dlaplace_cdf_elementwise_f64 | dlaplace.cdf |
| scifort_dlaplace_probability_bridge | dlaplace_isf | scifort_dlaplace_isf_f64 | scifort_dlaplace_isf_vec_f64 |  | scifort_dlaplace_isf_elementwise_f64 | dlaplace.isf |
| scifort_dlaplace_probability_bridge | dlaplace_logcdf | scifort_dlaplace_logcdf_f64 | scifort_dlaplace_logcdf_vec_f64 |  | scifort_dlaplace_logcdf_elementwise_f64 | dlaplace.logcdf |
| scifort_dlaplace_probability_bridge | dlaplace_logpmf | scifort_dlaplace_logpmf_f64 | scifort_dlaplace_logpmf_vec_f64 |  | scifort_dlaplace_logpmf_elementwise_f64 | dlaplace.logpmf |
| scifort_dlaplace_probability_bridge | dlaplace_logsf | scifort_dlaplace_logsf_f64 | scifort_dlaplace_logsf_vec_f64 |  | scifort_dlaplace_logsf_elementwise_f64 | dlaplace.logsf |
| scifort_dlaplace_probability_bridge | dlaplace_pmf | scifort_dlaplace_pmf_f64 | scifort_dlaplace_pmf_vec_f64 |  | scifort_dlaplace_pmf_elementwise_f64 | dlaplace.pmf |
| scifort_dlaplace_probability_bridge | dlaplace_ppf | scifort_dlaplace_ppf_f64 | scifort_dlaplace_ppf_vec_f64 |  | scifort_dlaplace_ppf_elementwise_f64 | dlaplace.ppf |
| scifort_dlaplace_probability_bridge | dlaplace_sf | scifort_dlaplace_sf_f64 | scifort_dlaplace_sf_vec_f64 |  | scifort_dlaplace_sf_elementwise_f64 | dlaplace.sf |
| scifort_dpareto_lognorm_probability_bridge | dpareto_lognorm_cdf | scifort_dpareto_lognorm_cdf_f64 | scifort_dpareto_lognorm_cdf_vec_f64 |  | scifort_dpareto_lognorm_cdf_elementwise_f64 | dpareto_lognorm.cdf |
| scifort_dpareto_lognorm_probability_bridge | dpareto_lognorm_isf | scifort_dpareto_lognorm_isf_f64 | scifort_dpareto_lognorm_isf_vec_f64 |  | scifort_dpareto_lognorm_isf_elementwise_f64 | dpareto_lognorm.isf |
| scifort_dpareto_lognorm_probability_bridge | dpareto_lognorm_logcdf | scifort_dpareto_lognorm_logcdf_f64 | scifort_dpareto_lognorm_logcdf_vec_f64 |  | scifort_dpareto_lognorm_logcdf_elementwise_f64 | dpareto_lognorm.logcdf |
| scifort_dpareto_lognorm_probability_bridge | dpareto_lognorm_logpdf | scifort_dpareto_lognorm_logpdf_f64 | scifort_dpareto_lognorm_logpdf_vec_f64 |  | scifort_dpareto_lognorm_logpdf_elementwise_f64 | dpareto_lognorm.logpdf |
| scifort_dpareto_lognorm_probability_bridge | dpareto_lognorm_logsf | scifort_dpareto_lognorm_logsf_f64 | scifort_dpareto_lognorm_logsf_vec_f64 |  | scifort_dpareto_lognorm_logsf_elementwise_f64 | dpareto_lognorm.logsf |
| scifort_dpareto_lognorm_probability_bridge | dpareto_lognorm_pdf | scifort_dpareto_lognorm_pdf_f64 | scifort_dpareto_lognorm_pdf_vec_f64 |  | scifort_dpareto_lognorm_pdf_elementwise_f64 | dpareto_lognorm.pdf |
| scifort_dpareto_lognorm_probability_bridge | dpareto_lognorm_ppf | scifort_dpareto_lognorm_ppf_f64 | scifort_dpareto_lognorm_ppf_vec_f64 |  | scifort_dpareto_lognorm_ppf_elementwise_f64 | dpareto_lognorm.ppf |
| scifort_dpareto_lognorm_probability_bridge | dpareto_lognorm_sf | scifort_dpareto_lognorm_sf_f64 | scifort_dpareto_lognorm_sf_vec_f64 |  | scifort_dpareto_lognorm_sf_elementwise_f64 | dpareto_lognorm.sf |
| scifort_dweibull_probability_bridge | dweibull_cdf | scifort_dweibull_cdf_f64 | scifort_dweibull_cdf_vec_f64 |  | scifort_dweibull_cdf_elementwise_f64 | dweibull.cdf |
| scifort_dweibull_probability_bridge | dweibull_isf | scifort_dweibull_isf_f64 | scifort_dweibull_isf_vec_f64 |  | scifort_dweibull_isf_elementwise_f64 | dweibull.isf |
| scifort_dweibull_probability_bridge | dweibull_logcdf | scifort_dweibull_logcdf_f64 | scifort_dweibull_logcdf_vec_f64 |  | scifort_dweibull_logcdf_elementwise_f64 | dweibull.logcdf |
| scifort_dweibull_probability_bridge | dweibull_logpdf | scifort_dweibull_logpdf_f64 | scifort_dweibull_logpdf_vec_f64 |  | scifort_dweibull_logpdf_elementwise_f64 | dweibull.logpdf |
| scifort_dweibull_probability_bridge | dweibull_logsf | scifort_dweibull_logsf_f64 | scifort_dweibull_logsf_vec_f64 |  | scifort_dweibull_logsf_elementwise_f64 | dweibull.logsf |
| scifort_dweibull_probability_bridge | dweibull_pdf | scifort_dweibull_pdf_f64 | scifort_dweibull_pdf_vec_f64 |  | scifort_dweibull_pdf_elementwise_f64 | dweibull.pdf |
| scifort_dweibull_probability_bridge | dweibull_ppf | scifort_dweibull_ppf_f64 | scifort_dweibull_ppf_vec_f64 |  | scifort_dweibull_ppf_elementwise_f64 | dweibull.ppf |
| scifort_dweibull_probability_bridge | dweibull_sf | scifort_dweibull_sf_f64 | scifort_dweibull_sf_vec_f64 |  | scifort_dweibull_sf_elementwise_f64 | dweibull.sf |
| scifort_ecdf_bridge | ecdf_create |  |  | scifort_ecdf_create_f64 |  | ecdf_bridge.create |
| scifort_ecdf_bridge | ecdf_destroy |  |  | scifort_ecdf_destroy_f64 |  | ecdf_bridge.destroy |
| scifort_ecdf_bridge | ecdf_evaluate |  |  | scifort_ecdf_evaluate_f64 |  | ecdf_bridge.evaluate |
| scifort_ecdf_bridge | ecdf_info |  |  | scifort_ecdf_info_f64 |  | ecdf_bridge.info |
| scifort_ecdf_bridge | ecdf_interval |  |  | scifort_ecdf_interval_f64 |  | ecdf_bridge.interval |
| scifort_ecdf_bridge | ecdf_values |  |  | scifort_ecdf_values_f64 |  | ecdf_bridge.values |
| scifort_elementary_bridge | extra_agm | scifort_agm_f64 | scifort_agm_vec_f64 |  | scifort_agm_elementwise_f64 | elementary.agm |
| scifort_elementary_bridge | extra_cbrt | scifort_cbrt_f64 | scifort_cbrt_vec_f64 |  | scifort_cbrt_elementwise_f64 | elementary.cbrt |
| scifort_elementary_bridge | extra_cosdg | scifort_cosdg_f64 | scifort_cosdg_vec_f64 |  | scifort_cosdg_elementwise_f64 | elementary.cosdg |
| scifort_elementary_bridge | extra_cosm1 | scifort_cosm1_f64 | scifort_cosm1_vec_f64 |  | scifort_cosm1_elementwise_f64 | elementary.cosm1 |
| scifort_elementary_bridge | extra_cotdg | scifort_cotdg_f64 | scifort_cotdg_vec_f64 |  | scifort_cotdg_elementwise_f64 | elementary.cotdg |
| scifort_elementary_bridge | extra_diric | scifort_diric_f64 | scifort_diric_vec_f64 |  | scifort_diric_elementwise_f64 | elementary.diric |
| scifort_elementary_bridge | extra_exp10 | scifort_exp10_f64 | scifort_exp10_vec_f64 |  | scifort_exp10_elementwise_f64 | elementary.exp10 |
| scifort_elementary_bridge | extra_exp2 | scifort_exp2_f64 | scifort_exp2_vec_f64 |  | scifort_exp2_elementwise_f64 | elementary.exp2 |
| scifort_elementary_bridge | extra_huber | scifort_huber_f64 | scifort_huber_vec_f64 |  | scifort_huber_elementwise_f64 | elementary.huber |
| scifort_elementary_bridge | extra_pseudo_huber | scifort_pseudo_huber_f64 | scifort_pseudo_huber_vec_f64 |  | scifort_pseudo_huber_elementwise_f64 | elementary.pseudo_huber |
| scifort_elementary_bridge | extra_radian | scifort_radian_f64 | scifort_radian_vec_f64 |  | scifort_radian_elementwise_f64 | elementary.radian |
| scifort_elementary_bridge | extra_round | scifort_round_f64 | scifort_round_vec_f64 |  | scifort_round_elementwise_f64 | elementary.round |
| scifort_elementary_bridge | extra_sinc | scifort_sinc_f64 | scifort_sinc_vec_f64 |  | scifort_sinc_elementwise_f64 | elementary.sinc |
| scifort_elementary_bridge | extra_sindg | scifort_sindg_f64 | scifort_sindg_vec_f64 |  | scifort_sindg_elementwise_f64 | elementary.sindg |
| scifort_elementary_bridge | extra_tandg | scifort_tandg_f64 | scifort_tandg_vec_f64 |  | scifort_tandg_elementwise_f64 | elementary.tandg |
| scifort_ellipsoidal_values_bridge | values_ellip_harm |  |  | scifort_ellip_harm_f64 |  | ellipsoidal_values.ellip_harm |
| scifort_ellipsoidal_values_bridge | values_ellip_harm_2 |  |  | scifort_ellip_harm_2_f64 |  | ellipsoidal_values.ellip_harm_2 |
| scifort_ellipsoidal_values_bridge | values_ellip_harm_2_array |  |  | scifort_ellip_harm_2_array_f64 |  | ellipsoidal_values.ellip_harm_2_array |
| scifort_ellipsoidal_values_bridge | values_ellip_harm_array |  |  | scifort_ellip_harm_array_f64 |  | ellipsoidal_values.ellip_harm_array |
| scifort_ellipsoidal_values_bridge | values_ellip_normal |  |  | scifort_ellip_normal_f64 |  | ellipsoidal_values.ellip_normal |
| scifort_ellipsoidal_values_bridge | values_ellip_normal_array |  |  | scifort_ellip_normal_array_f64 |  | ellipsoidal_values.ellip_normal_array |
| scifort_erlang_probability_bridge | erlang_cdf | scifort_erlang_cdf_f64 | scifort_erlang_cdf_vec_f64 |  | scifort_erlang_cdf_elementwise_f64 | erlang.cdf |
| scifort_erlang_probability_bridge | erlang_isf | scifort_erlang_isf_f64 | scifort_erlang_isf_vec_f64 |  | scifort_erlang_isf_elementwise_f64 | erlang.isf |
| scifort_erlang_probability_bridge | erlang_logcdf | scifort_erlang_logcdf_f64 | scifort_erlang_logcdf_vec_f64 |  | scifort_erlang_logcdf_elementwise_f64 | erlang.logcdf |
| scifort_erlang_probability_bridge | erlang_logpdf | scifort_erlang_logpdf_f64 | scifort_erlang_logpdf_vec_f64 |  | scifort_erlang_logpdf_elementwise_f64 | erlang.logpdf |
| scifort_erlang_probability_bridge | erlang_logsf | scifort_erlang_logsf_f64 | scifort_erlang_logsf_vec_f64 |  | scifort_erlang_logsf_elementwise_f64 | erlang.logsf |
| scifort_erlang_probability_bridge | erlang_pdf | scifort_erlang_pdf_f64 | scifort_erlang_pdf_vec_f64 |  | scifort_erlang_pdf_elementwise_f64 | erlang.pdf |
| scifort_erlang_probability_bridge | erlang_ppf | scifort_erlang_ppf_f64 | scifort_erlang_ppf_vec_f64 |  | scifort_erlang_ppf_elementwise_f64 | erlang.ppf |
| scifort_erlang_probability_bridge | erlang_sf | scifort_erlang_sf_f64 | scifort_erlang_sf_vec_f64 |  | scifort_erlang_sf_elementwise_f64 | erlang.sf |
| scifort_exponential | exponential_cdf | scifort_exponential_cdf_f64 | scifort_exponential_cdf_vec_f64 |  | scifort_exponential_cdf_elementwise_f64 | exponential.cdf |
| scifort_exponential | exponential_isf | scifort_exponential_isf_f64 | scifort_exponential_isf_vec_f64 |  | scifort_exponential_isf_elementwise_f64 | exponential.isf |
| scifort_exponential | exponential_logcdf | scifort_exponential_logcdf_f64 | scifort_exponential_logcdf_vec_f64 |  | scifort_exponential_logcdf_elementwise_f64 | exponential.logcdf |
| scifort_exponential | exponential_logpdf | scifort_exponential_logpdf_f64 | scifort_exponential_logpdf_vec_f64 |  | scifort_exponential_logpdf_elementwise_f64 | exponential.logpdf |
| scifort_exponential | exponential_logsf | scifort_exponential_logsf_f64 | scifort_exponential_logsf_vec_f64 |  | scifort_exponential_logsf_elementwise_f64 | exponential.logsf |
| scifort_exponential | exponential_pdf | scifort_exponential_pdf_f64 | scifort_exponential_pdf_vec_f64 |  | scifort_exponential_pdf_elementwise_f64 | exponential.pdf |
| scifort_exponential | exponential_ppf | scifort_exponential_ppf_f64 | scifort_exponential_ppf_vec_f64 |  | scifort_exponential_ppf_elementwise_f64 | exponential.ppf |
| scifort_exponential | exponential_sf | scifort_exponential_sf_f64 | scifort_exponential_sf_vec_f64 |  | scifort_exponential_sf_elementwise_f64 | exponential.sf |
| scifort_exponnorm_probability_bridge | exponnorm_cdf | scifort_exponnorm_cdf_f64 | scifort_exponnorm_cdf_vec_f64 |  | scifort_exponnorm_cdf_elementwise_f64 | exponnorm.cdf |
| scifort_exponnorm_probability_bridge | exponnorm_isf | scifort_exponnorm_isf_f64 | scifort_exponnorm_isf_vec_f64 |  | scifort_exponnorm_isf_elementwise_f64 | exponnorm.isf |
| scifort_exponnorm_probability_bridge | exponnorm_logcdf | scifort_exponnorm_logcdf_f64 | scifort_exponnorm_logcdf_vec_f64 |  | scifort_exponnorm_logcdf_elementwise_f64 | exponnorm.logcdf |
| scifort_exponnorm_probability_bridge | exponnorm_logpdf | scifort_exponnorm_logpdf_f64 | scifort_exponnorm_logpdf_vec_f64 |  | scifort_exponnorm_logpdf_elementwise_f64 | exponnorm.logpdf |
| scifort_exponnorm_probability_bridge | exponnorm_logsf | scifort_exponnorm_logsf_f64 | scifort_exponnorm_logsf_vec_f64 |  | scifort_exponnorm_logsf_elementwise_f64 | exponnorm.logsf |
| scifort_exponnorm_probability_bridge | exponnorm_pdf | scifort_exponnorm_pdf_f64 | scifort_exponnorm_pdf_vec_f64 |  | scifort_exponnorm_pdf_elementwise_f64 | exponnorm.pdf |
| scifort_exponnorm_probability_bridge | exponnorm_ppf | scifort_exponnorm_ppf_f64 | scifort_exponnorm_ppf_vec_f64 |  | scifort_exponnorm_ppf_elementwise_f64 | exponnorm.ppf |
| scifort_exponnorm_probability_bridge | exponnorm_sf | scifort_exponnorm_sf_f64 | scifort_exponnorm_sf_vec_f64 |  | scifort_exponnorm_sf_elementwise_f64 | exponnorm.sf |
| scifort_exponpow_probability_bridge | exponpow_cdf | scifort_exponpow_cdf_f64 | scifort_exponpow_cdf_vec_f64 |  | scifort_exponpow_cdf_elementwise_f64 | exponpow.cdf |
| scifort_exponpow_probability_bridge | exponpow_isf | scifort_exponpow_isf_f64 | scifort_exponpow_isf_vec_f64 |  | scifort_exponpow_isf_elementwise_f64 | exponpow.isf |
| scifort_exponpow_probability_bridge | exponpow_logcdf | scifort_exponpow_logcdf_f64 | scifort_exponpow_logcdf_vec_f64 |  | scifort_exponpow_logcdf_elementwise_f64 | exponpow.logcdf |
| scifort_exponpow_probability_bridge | exponpow_logpdf | scifort_exponpow_logpdf_f64 | scifort_exponpow_logpdf_vec_f64 |  | scifort_exponpow_logpdf_elementwise_f64 | exponpow.logpdf |
| scifort_exponpow_probability_bridge | exponpow_logsf | scifort_exponpow_logsf_f64 | scifort_exponpow_logsf_vec_f64 |  | scifort_exponpow_logsf_elementwise_f64 | exponpow.logsf |
| scifort_exponpow_probability_bridge | exponpow_pdf | scifort_exponpow_pdf_f64 | scifort_exponpow_pdf_vec_f64 |  | scifort_exponpow_pdf_elementwise_f64 | exponpow.pdf |
| scifort_exponpow_probability_bridge | exponpow_ppf | scifort_exponpow_ppf_f64 | scifort_exponpow_ppf_vec_f64 |  | scifort_exponpow_ppf_elementwise_f64 | exponpow.ppf |
| scifort_exponpow_probability_bridge | exponpow_sf | scifort_exponpow_sf_f64 | scifort_exponpow_sf_vec_f64 |  | scifort_exponpow_sf_elementwise_f64 | exponpow.sf |
| scifort_exponweib_probability_bridge | exponweib_cdf | scifort_exponweib_cdf_f64 | scifort_exponweib_cdf_vec_f64 |  | scifort_exponweib_cdf_elementwise_f64 | exponweib.cdf |
| scifort_exponweib_probability_bridge | exponweib_isf | scifort_exponweib_isf_f64 | scifort_exponweib_isf_vec_f64 |  | scifort_exponweib_isf_elementwise_f64 | exponweib.isf |
| scifort_exponweib_probability_bridge | exponweib_logcdf | scifort_exponweib_logcdf_f64 | scifort_exponweib_logcdf_vec_f64 |  | scifort_exponweib_logcdf_elementwise_f64 | exponweib.logcdf |
| scifort_exponweib_probability_bridge | exponweib_logpdf | scifort_exponweib_logpdf_f64 | scifort_exponweib_logpdf_vec_f64 |  | scifort_exponweib_logpdf_elementwise_f64 | exponweib.logpdf |
| scifort_exponweib_probability_bridge | exponweib_logsf | scifort_exponweib_logsf_f64 | scifort_exponweib_logsf_vec_f64 |  | scifort_exponweib_logsf_elementwise_f64 | exponweib.logsf |
| scifort_exponweib_probability_bridge | exponweib_pdf | scifort_exponweib_pdf_f64 | scifort_exponweib_pdf_vec_f64 |  | scifort_exponweib_pdf_elementwise_f64 | exponweib.pdf |
| scifort_exponweib_probability_bridge | exponweib_ppf | scifort_exponweib_ppf_f64 | scifort_exponweib_ppf_vec_f64 |  | scifort_exponweib_ppf_elementwise_f64 | exponweib.ppf |
| scifort_exponweib_probability_bridge | exponweib_sf | scifort_exponweib_sf_f64 | scifort_exponweib_sf_vec_f64 |  | scifort_exponweib_sf_elementwise_f64 | exponweib.sf |
| scifort_f_probability_bridge | f_cdf | scifort_f_cdf_f64 | scifort_f_cdf_vec_f64 |  | scifort_f_cdf_elementwise_f64 | f.cdf |
| scifort_f_probability_bridge | f_isf | scifort_f_isf_f64 | scifort_f_isf_vec_f64 |  | scifort_f_isf_elementwise_f64 | f.isf |
| scifort_f_probability_bridge | f_logcdf | scifort_f_logcdf_f64 | scifort_f_logcdf_vec_f64 |  | scifort_f_logcdf_elementwise_f64 | f.logcdf |
| scifort_f_probability_bridge | f_logpdf | scifort_f_logpdf_f64 | scifort_f_logpdf_vec_f64 |  | scifort_f_logpdf_elementwise_f64 | f.logpdf |
| scifort_f_probability_bridge | f_logsf | scifort_f_logsf_f64 | scifort_f_logsf_vec_f64 |  | scifort_f_logsf_elementwise_f64 | f.logsf |
| scifort_f_probability_bridge | f_pdf | scifort_f_pdf_f64 | scifort_f_pdf_vec_f64 |  | scifort_f_pdf_elementwise_f64 | f.pdf |
| scifort_f_probability_bridge | f_ppf | scifort_f_ppf_f64 | scifort_f_ppf_vec_f64 |  | scifort_f_ppf_elementwise_f64 | f.ppf |
| scifort_f_probability_bridge | f_sf | scifort_f_sf_f64 | scifort_f_sf_vec_f64 |  | scifort_f_sf_elementwise_f64 | f.sf |
| scifort_fatiguelife_probability_bridge | fatiguelife_cdf | scifort_fatiguelife_cdf_f64 | scifort_fatiguelife_cdf_vec_f64 |  | scifort_fatiguelife_cdf_elementwise_f64 | fatiguelife.cdf |
| scifort_fatiguelife_probability_bridge | fatiguelife_isf | scifort_fatiguelife_isf_f64 | scifort_fatiguelife_isf_vec_f64 |  | scifort_fatiguelife_isf_elementwise_f64 | fatiguelife.isf |
| scifort_fatiguelife_probability_bridge | fatiguelife_logcdf | scifort_fatiguelife_logcdf_f64 | scifort_fatiguelife_logcdf_vec_f64 |  | scifort_fatiguelife_logcdf_elementwise_f64 | fatiguelife.logcdf |
| scifort_fatiguelife_probability_bridge | fatiguelife_logpdf | scifort_fatiguelife_logpdf_f64 | scifort_fatiguelife_logpdf_vec_f64 |  | scifort_fatiguelife_logpdf_elementwise_f64 | fatiguelife.logpdf |
| scifort_fatiguelife_probability_bridge | fatiguelife_logsf | scifort_fatiguelife_logsf_f64 | scifort_fatiguelife_logsf_vec_f64 |  | scifort_fatiguelife_logsf_elementwise_f64 | fatiguelife.logsf |
| scifort_fatiguelife_probability_bridge | fatiguelife_pdf | scifort_fatiguelife_pdf_f64 | scifort_fatiguelife_pdf_vec_f64 |  | scifort_fatiguelife_pdf_elementwise_f64 | fatiguelife.pdf |
| scifort_fatiguelife_probability_bridge | fatiguelife_ppf | scifort_fatiguelife_ppf_f64 | scifort_fatiguelife_ppf_vec_f64 |  | scifort_fatiguelife_ppf_elementwise_f64 | fatiguelife.ppf |
| scifort_fatiguelife_probability_bridge | fatiguelife_sf | scifort_fatiguelife_sf_f64 | scifort_fatiguelife_sf_vec_f64 |  | scifort_fatiguelife_sf_elementwise_f64 | fatiguelife.sf |
| scifort_fft_hankel_bridge | fht |  |  | scifort_fft_hankel_fht |  | fft_hankel.fht |
| scifort_fft_hankel_bridge | fht_nd |  |  | scifort_fft_hankel_fht_nd |  | fft_hankel.fht_nd |
| scifort_fft_hankel_bridge | fhtoffset |  |  | scifort_fft_hankel_fhtoffset |  | fft_hankel.fhtoffset |
| scifort_fft_hankel_bridge | ifht |  |  | scifort_fft_hankel_ifht |  | fft_hankel.ifht |
| scifort_fft_hankel_bridge | ifht_nd |  |  | scifort_fft_hankel_ifht_nd |  | fft_hankel.ifht_nd |
| scifort_fft_nd_bridge | dctn_complex |  |  | scifort_fft_nd_complex_dctn_complex |  | fft_nd_complex.dctn_complex |
| scifort_fft_nd_bridge | dctn_real |  |  | scifort_fft_nd_real_dctn_real |  | fft_nd_real.dctn_real |
| scifort_fft_nd_bridge | dstn_complex |  |  | scifort_fft_nd_complex_dstn_complex |  | fft_nd_complex.dstn_complex |
| scifort_fft_nd_bridge | dstn_real |  |  | scifort_fft_nd_real_dstn_real |  | fft_nd_real.dstn_real |
| scifort_fft_nd_bridge | fft2_complex |  |  | scifort_fft_nd_complex_fft2_complex |  | fft_nd_complex.fft2_complex |
| scifort_fft_nd_bridge | fft2_real |  |  | scifort_fft_nd_real_fft2_real |  | fft_nd_real.fft2_real |
| scifort_fft_nd_bridge | fftn_complex |  |  | scifort_fft_nd_complex_fftn_complex |  | fft_nd_complex.fftn_complex |
| scifort_fft_nd_bridge | fftn_real |  |  | scifort_fft_nd_real_fftn_real |  | fft_nd_real.fftn_real |
| scifort_fft_nd_bridge | fftshift_nd_complex |  |  | scifort_fft_nd_complex_fftshift_nd_complex |  | fft_nd_complex.fftshift_nd_complex |
| scifort_fft_nd_bridge | fftshift_nd_real |  |  | scifort_fft_nd_real_fftshift_nd_real |  | fft_nd_real.fftshift_nd_real |
| scifort_fft_nd_bridge | hfft2_complex |  |  | scifort_fft_nd_complex_hfft2_complex |  | fft_nd_complex.hfft2_complex |
| scifort_fft_nd_bridge | hfft2_real |  |  | scifort_fft_nd_real_hfft2_real |  | fft_nd_real.hfft2_real |
| scifort_fft_nd_bridge | hfftn_complex |  |  | scifort_fft_nd_complex_hfftn_complex |  | fft_nd_complex.hfftn_complex |
| scifort_fft_nd_bridge | hfftn_real |  |  | scifort_fft_nd_real_hfftn_real |  | fft_nd_real.hfftn_real |
| scifort_fft_nd_bridge | idctn_complex |  |  | scifort_fft_nd_complex_idctn_complex |  | fft_nd_complex.idctn_complex |
| scifort_fft_nd_bridge | idctn_real |  |  | scifort_fft_nd_real_idctn_real |  | fft_nd_real.idctn_real |
| scifort_fft_nd_bridge | idstn_complex |  |  | scifort_fft_nd_complex_idstn_complex |  | fft_nd_complex.idstn_complex |
| scifort_fft_nd_bridge | idstn_real |  |  | scifort_fft_nd_real_idstn_real |  | fft_nd_real.idstn_real |
| scifort_fft_nd_bridge | ifft2_complex |  |  | scifort_fft_nd_complex_ifft2_complex |  | fft_nd_complex.ifft2_complex |
| scifort_fft_nd_bridge | ifft2_real |  |  | scifort_fft_nd_real_ifft2_real |  | fft_nd_real.ifft2_real |
| scifort_fft_nd_bridge | ifftn_complex |  |  | scifort_fft_nd_complex_ifftn_complex |  | fft_nd_complex.ifftn_complex |
| scifort_fft_nd_bridge | ifftn_real |  |  | scifort_fft_nd_real_ifftn_real |  | fft_nd_real.ifftn_real |
| scifort_fft_nd_bridge | ifftshift_nd_complex |  |  | scifort_fft_nd_complex_ifftshift_nd_complex |  | fft_nd_complex.ifftshift_nd_complex |
| scifort_fft_nd_bridge | ifftshift_nd_real |  |  | scifort_fft_nd_real_ifftshift_nd_real |  | fft_nd_real.ifftshift_nd_real |
| scifort_fft_nd_bridge | ihfft2_real |  |  | scifort_fft_nd_real_ihfft2_real |  | fft_nd_real.ihfft2_real |
| scifort_fft_nd_bridge | ihfftn_real |  |  | scifort_fft_nd_real_ihfftn_real |  | fft_nd_real.ihfftn_real |
| scifort_fft_nd_bridge | irfft2_complex |  |  | scifort_fft_nd_complex_irfft2_complex |  | fft_nd_complex.irfft2_complex |
| scifort_fft_nd_bridge | irfft2_real |  |  | scifort_fft_nd_real_irfft2_real |  | fft_nd_real.irfft2_real |
| scifort_fft_nd_bridge | irfftn_complex |  |  | scifort_fft_nd_complex_irfftn_complex |  | fft_nd_complex.irfftn_complex |
| scifort_fft_nd_bridge | irfftn_real |  |  | scifort_fft_nd_real_irfftn_real |  | fft_nd_real.irfftn_real |
| scifort_fft_nd_bridge | rfft2_real |  |  | scifort_fft_nd_real_rfft2_real |  | fft_nd_real.rfft2_real |
| scifort_fft_nd_bridge | rfftn_real |  |  | scifort_fft_nd_real_rfftn_real |  | fft_nd_real.rfftn_real |
| scifort_fft_plan_bridge | plan_clear |  |  | scifort_fft_plan_clear |  | fft_plans.plan_clear |
| scifort_fft_plan_bridge | plan_create |  |  | scifort_fft_plan_create |  | fft_plans.plan_create |
| scifort_fft_plan_bridge | plan_destroy |  |  | scifort_fft_plan_destroy |  | fft_plans.plan_destroy |
| scifort_fft_plan_bridge | plan_execute |  |  | scifort_fft_plan_execute |  | fft_plans.plan_execute |
| scifort_fft_plan_bridge | plan_initialize |  |  | scifort_fft_plan_initialize |  | fft_plans.plan_initialize |
| scifort_fft_plan_bridge | plan_length |  |  | scifort_fft_plan_length |  | fft_plans.plan_length |
| scifort_fft_vectors_bridge | dct_complex |  |  | scifort_fft_vectors_complex_dct_complex |  | fft_vectors_complex.dct_complex |
| scifort_fft_vectors_bridge | dct_real |  |  | scifort_fft_vectors_real_dct_real |  | fft_vectors_real.dct_real |
| scifort_fft_vectors_bridge | dst_complex |  |  | scifort_fft_vectors_complex_dst_complex |  | fft_vectors_complex.dst_complex |
| scifort_fft_vectors_bridge | dst_real |  |  | scifort_fft_vectors_real_dst_real |  | fft_vectors_real.dst_real |
| scifort_fft_vectors_bridge | fft_complex |  |  | scifort_fft_vectors_complex_fft_complex |  | fft_vectors_complex.fft_complex |
| scifort_fft_vectors_bridge | fft_real |  |  | scifort_fft_vectors_real_fft_real |  | fft_vectors_real.fft_real |
| scifort_fft_vectors_bridge | fftfreq |  |  | scifort_fft_utilities_fftfreq |  | fft_utilities.fftfreq |
| scifort_fft_vectors_bridge | fftshift_complex |  |  | scifort_fft_vectors_complex_fftshift_complex |  | fft_vectors_complex.fftshift_complex |
| scifort_fft_vectors_bridge | fftshift_real |  |  | scifort_fft_vectors_real_fftshift_real |  | fft_vectors_real.fftshift_real |
| scifort_fft_vectors_bridge | hfft_complex |  |  | scifort_fft_vectors_complex_hfft_complex |  | fft_vectors_complex.hfft_complex |
| scifort_fft_vectors_bridge | hfft_real |  |  | scifort_fft_vectors_real_hfft_real |  | fft_vectors_real.hfft_real |
| scifort_fft_vectors_bridge | idct_complex |  |  | scifort_fft_vectors_complex_idct_complex |  | fft_vectors_complex.idct_complex |
| scifort_fft_vectors_bridge | idct_real |  |  | scifort_fft_vectors_real_idct_real |  | fft_vectors_real.idct_real |
| scifort_fft_vectors_bridge | idst_complex |  |  | scifort_fft_vectors_complex_idst_complex |  | fft_vectors_complex.idst_complex |
| scifort_fft_vectors_bridge | idst_real |  |  | scifort_fft_vectors_real_idst_real |  | fft_vectors_real.idst_real |
| scifort_fft_vectors_bridge | ifft_complex |  |  | scifort_fft_vectors_complex_ifft_complex |  | fft_vectors_complex.ifft_complex |
| scifort_fft_vectors_bridge | ifft_real |  |  | scifort_fft_vectors_real_ifft_real |  | fft_vectors_real.ifft_real |
| scifort_fft_vectors_bridge | ifftshift_complex |  |  | scifort_fft_vectors_complex_ifftshift_complex |  | fft_vectors_complex.ifftshift_complex |
| scifort_fft_vectors_bridge | ifftshift_real |  |  | scifort_fft_vectors_real_ifftshift_real |  | fft_vectors_real.ifftshift_real |
| scifort_fft_vectors_bridge | ihfft |  |  | scifort_fft_vectors_real_ihfft |  | fft_vectors_real.ihfft |
| scifort_fft_vectors_bridge | irfft_complex |  |  | scifort_fft_vectors_complex_irfft_complex |  | fft_vectors_complex.irfft_complex |
| scifort_fft_vectors_bridge | irfft_real |  |  | scifort_fft_vectors_real_irfft_real |  | fft_vectors_real.irfft_real |
| scifort_fft_vectors_bridge | next_fast_len |  |  | scifort_fft_utilities_next_fast_len |  | fft_utilities.next_fast_len |
| scifort_fft_vectors_bridge | prev_fast_len |  |  | scifort_fft_utilities_prev_fast_len |  | fft_utilities.prev_fast_len |
| scifort_fft_vectors_bridge | rfft |  |  | scifort_fft_vectors_real_rfft |  | fft_vectors_real.rfft |
| scifort_fft_vectors_bridge | rfftfreq |  |  | scifort_fft_utilities_rfftfreq |  | fft_utilities.rfftfreq |
| scifort_fisk_probability_bridge | fisk_cdf | scifort_fisk_cdf_f64 | scifort_fisk_cdf_vec_f64 |  | scifort_fisk_cdf_elementwise_f64 | fisk.cdf |
| scifort_fisk_probability_bridge | fisk_isf | scifort_fisk_isf_f64 | scifort_fisk_isf_vec_f64 |  | scifort_fisk_isf_elementwise_f64 | fisk.isf |
| scifort_fisk_probability_bridge | fisk_logcdf | scifort_fisk_logcdf_f64 | scifort_fisk_logcdf_vec_f64 |  | scifort_fisk_logcdf_elementwise_f64 | fisk.logcdf |
| scifort_fisk_probability_bridge | fisk_logpdf | scifort_fisk_logpdf_f64 | scifort_fisk_logpdf_vec_f64 |  | scifort_fisk_logpdf_elementwise_f64 | fisk.logpdf |
| scifort_fisk_probability_bridge | fisk_logsf | scifort_fisk_logsf_f64 | scifort_fisk_logsf_vec_f64 |  | scifort_fisk_logsf_elementwise_f64 | fisk.logsf |
| scifort_fisk_probability_bridge | fisk_pdf | scifort_fisk_pdf_f64 | scifort_fisk_pdf_vec_f64 |  | scifort_fisk_pdf_elementwise_f64 | fisk.pdf |
| scifort_fisk_probability_bridge | fisk_ppf | scifort_fisk_ppf_f64 | scifort_fisk_ppf_vec_f64 |  | scifort_fisk_ppf_elementwise_f64 | fisk.ppf |
| scifort_fisk_probability_bridge | fisk_sf | scifort_fisk_sf_f64 | scifort_fisk_sf_vec_f64 |  | scifort_fisk_sf_elementwise_f64 | fisk.sf |
| scifort_fit_batch_bridge | fit_batch_alpha |  |  | scifort_alpha_fit_batch_f64 |  | fit_batch.alpha |
| scifort_fit_batch_bridge | fit_batch_alpha_censored |  |  | scifort_alpha_fit_censored_batch_f64 |  | fit_batch.alpha_censored |
| scifort_fit_batch_bridge | fit_batch_anglit |  |  | scifort_anglit_fit_batch_f64 |  | fit_batch.anglit |
| scifort_fit_batch_bridge | fit_batch_anglit_censored |  |  | scifort_anglit_fit_censored_batch_f64 |  | fit_batch.anglit_censored |
| scifort_fit_batch_bridge | fit_batch_arcsine |  |  | scifort_arcsine_fit_batch_f64 |  | fit_batch.arcsine |
| scifort_fit_batch_bridge | fit_batch_arcsine_censored |  |  | scifort_arcsine_fit_censored_batch_f64 |  | fit_batch.arcsine_censored |
| scifort_fit_batch_bridge | fit_batch_argus |  |  | scifort_argus_fit_batch_f64 |  | fit_batch.argus |
| scifort_fit_batch_bridge | fit_batch_argus_censored |  |  | scifort_argus_fit_censored_batch_f64 |  | fit_batch.argus_censored |
| scifort_fit_batch_bridge | fit_batch_bernoulli |  |  | scifort_bernoulli_fit_batch_f64 |  | fit_batch.bernoulli |
| scifort_fit_batch_bridge | fit_batch_bernoulli_int |  |  | scifort_bernoulli_fit_int_batch_f64 |  | fit_batch.bernoulli_int |
| scifort_fit_batch_bridge | fit_batch_beta |  |  | scifort_beta_fit_batch_f64 |  | fit_batch.beta |
| scifort_fit_batch_bridge | fit_batch_beta_censored |  |  | scifort_beta_fit_censored_batch_f64 |  | fit_batch.beta_censored |
| scifort_fit_batch_bridge | fit_batch_betabinom |  |  | scifort_betabinom_fit_batch_f64 |  | fit_batch.betabinom |
| scifort_fit_batch_bridge | fit_batch_betabinom_int |  |  | scifort_betabinom_fit_int_batch_f64 |  | fit_batch.betabinom_int |
| scifort_fit_batch_bridge | fit_batch_betanbinom |  |  | scifort_betanbinom_fit_batch_f64 |  | fit_batch.betanbinom |
| scifort_fit_batch_bridge | fit_batch_betanbinom_int |  |  | scifort_betanbinom_fit_int_batch_f64 |  | fit_batch.betanbinom_int |
| scifort_fit_batch_bridge | fit_batch_betaprime |  |  | scifort_betaprime_fit_batch_f64 |  | fit_batch.betaprime |
| scifort_fit_batch_bridge | fit_batch_betaprime_censored |  |  | scifort_betaprime_fit_censored_batch_f64 |  | fit_batch.betaprime_censored |
| scifort_fit_batch_bridge | fit_batch_binomial |  |  | scifort_binomial_fit_batch_f64 |  | fit_batch.binomial |
| scifort_fit_batch_bridge | fit_batch_binomial_int |  |  | scifort_binomial_fit_int_batch_f64 |  | fit_batch.binomial_int |
| scifort_fit_batch_bridge | fit_batch_boltzmann |  |  | scifort_boltzmann_fit_batch_f64 |  | fit_batch.boltzmann |
| scifort_fit_batch_bridge | fit_batch_boltzmann_int |  |  | scifort_boltzmann_fit_int_batch_f64 |  | fit_batch.boltzmann_int |
| scifort_fit_batch_bridge | fit_batch_bradford |  |  | scifort_bradford_fit_batch_f64 |  | fit_batch.bradford |
| scifort_fit_batch_bridge | fit_batch_bradford_censored |  |  | scifort_bradford_fit_censored_batch_f64 |  | fit_batch.bradford_censored |
| scifort_fit_batch_bridge | fit_batch_burr |  |  | scifort_burr_fit_batch_f64 |  | fit_batch.burr |
| scifort_fit_batch_bridge | fit_batch_burr12 |  |  | scifort_burr12_fit_batch_f64 |  | fit_batch.burr12 |
| scifort_fit_batch_bridge | fit_batch_burr12_censored |  |  | scifort_burr12_fit_censored_batch_f64 |  | fit_batch.burr12_censored |
| scifort_fit_batch_bridge | fit_batch_burr_censored |  |  | scifort_burr_fit_censored_batch_f64 |  | fit_batch.burr_censored |
| scifort_fit_batch_bridge | fit_batch_cauchy |  |  | scifort_cauchy_fit_batch_f64 |  | fit_batch.cauchy |
| scifort_fit_batch_bridge | fit_batch_cauchy_censored |  |  | scifort_cauchy_fit_censored_batch_f64 |  | fit_batch.cauchy_censored |
| scifort_fit_batch_bridge | fit_batch_chi |  |  | scifort_chi_fit_batch_f64 |  | fit_batch.chi |
| scifort_fit_batch_bridge | fit_batch_chi2 |  |  | scifort_chi2_fit_batch_f64 |  | fit_batch.chi2 |
| scifort_fit_batch_bridge | fit_batch_chi2_censored |  |  | scifort_chi2_fit_censored_batch_f64 |  | fit_batch.chi2_censored |
| scifort_fit_batch_bridge | fit_batch_chi_censored |  |  | scifort_chi_fit_censored_batch_f64 |  | fit_batch.chi_censored |
| scifort_fit_batch_bridge | fit_batch_cosine |  |  | scifort_cosine_fit_batch_f64 |  | fit_batch.cosine |
| scifort_fit_batch_bridge | fit_batch_cosine_censored |  |  | scifort_cosine_fit_censored_batch_f64 |  | fit_batch.cosine_censored |
| scifort_fit_batch_bridge | fit_batch_crystalball |  |  | scifort_crystalball_fit_batch_f64 |  | fit_batch.crystalball |
| scifort_fit_batch_bridge | fit_batch_crystalball_censored |  |  | scifort_crystalball_fit_censored_batch_f64 |  | fit_batch.crystalball_censored |
| scifort_fit_batch_bridge | fit_batch_dgamma |  |  | scifort_dgamma_fit_batch_f64 |  | fit_batch.dgamma |
| scifort_fit_batch_bridge | fit_batch_dgamma_censored |  |  | scifort_dgamma_fit_censored_batch_f64 |  | fit_batch.dgamma_censored |
| scifort_fit_batch_bridge | fit_batch_dlaplace |  |  | scifort_dlaplace_fit_batch_f64 |  | fit_batch.dlaplace |
| scifort_fit_batch_bridge | fit_batch_dlaplace_int |  |  | scifort_dlaplace_fit_int_batch_f64 |  | fit_batch.dlaplace_int |
| scifort_fit_batch_bridge | fit_batch_dpareto_lognorm |  |  | scifort_dpareto_lognorm_fit_batch_f64 |  | fit_batch.dpareto_lognorm |
| scifort_fit_batch_bridge | fit_batch_dpareto_lognorm_censored |  |  | scifort_dpareto_lognorm_fit_censored_batch_f64 |  | fit_batch.dpareto_lognorm_censored |
| scifort_fit_batch_bridge | fit_batch_dweibull |  |  | scifort_dweibull_fit_batch_f64 |  | fit_batch.dweibull |
| scifort_fit_batch_bridge | fit_batch_dweibull_censored |  |  | scifort_dweibull_fit_censored_batch_f64 |  | fit_batch.dweibull_censored |
| scifort_fit_batch_bridge | fit_batch_erlang |  |  | scifort_erlang_fit_batch_f64 |  | fit_batch.erlang |
| scifort_fit_batch_bridge | fit_batch_erlang_censored |  |  | scifort_erlang_fit_censored_batch_f64 |  | fit_batch.erlang_censored |
| scifort_fit_batch_bridge | fit_batch_exponential |  |  | scifort_exponential_fit_batch_f64 |  | fit_batch.exponential |
| scifort_fit_batch_bridge | fit_batch_exponential_censored |  |  | scifort_exponential_fit_censored_batch_f64 |  | fit_batch.exponential_censored |
| scifort_fit_batch_bridge | fit_batch_exponnorm |  |  | scifort_exponnorm_fit_batch_f64 |  | fit_batch.exponnorm |
| scifort_fit_batch_bridge | fit_batch_exponnorm_censored |  |  | scifort_exponnorm_fit_censored_batch_f64 |  | fit_batch.exponnorm_censored |
| scifort_fit_batch_bridge | fit_batch_exponpow |  |  | scifort_exponpow_fit_batch_f64 |  | fit_batch.exponpow |
| scifort_fit_batch_bridge | fit_batch_exponpow_censored |  |  | scifort_exponpow_fit_censored_batch_f64 |  | fit_batch.exponpow_censored |
| scifort_fit_batch_bridge | fit_batch_exponweib |  |  | scifort_exponweib_fit_batch_f64 |  | fit_batch.exponweib |
| scifort_fit_batch_bridge | fit_batch_exponweib_censored |  |  | scifort_exponweib_fit_censored_batch_f64 |  | fit_batch.exponweib_censored |
| scifort_fit_batch_bridge | fit_batch_f |  |  | scifort_f_fit_batch_f64 |  | fit_batch.f |
| scifort_fit_batch_bridge | fit_batch_f_censored |  |  | scifort_f_fit_censored_batch_f64 |  | fit_batch.f_censored |
| scifort_fit_batch_bridge | fit_batch_fatiguelife |  |  | scifort_fatiguelife_fit_batch_f64 |  | fit_batch.fatiguelife |
| scifort_fit_batch_bridge | fit_batch_fatiguelife_censored |  |  | scifort_fatiguelife_fit_censored_batch_f64 |  | fit_batch.fatiguelife_censored |
| scifort_fit_batch_bridge | fit_batch_fisk |  |  | scifort_fisk_fit_batch_f64 |  | fit_batch.fisk |
| scifort_fit_batch_bridge | fit_batch_fisk_censored |  |  | scifort_fisk_fit_censored_batch_f64 |  | fit_batch.fisk_censored |
| scifort_fit_batch_bridge | fit_batch_foldcauchy |  |  | scifort_foldcauchy_fit_batch_f64 |  | fit_batch.foldcauchy |
| scifort_fit_batch_bridge | fit_batch_foldcauchy_censored |  |  | scifort_foldcauchy_fit_censored_batch_f64 |  | fit_batch.foldcauchy_censored |
| scifort_fit_batch_bridge | fit_batch_foldnorm |  |  | scifort_foldnorm_fit_batch_f64 |  | fit_batch.foldnorm |
| scifort_fit_batch_bridge | fit_batch_foldnorm_censored |  |  | scifort_foldnorm_fit_censored_batch_f64 |  | fit_batch.foldnorm_censored |
| scifort_fit_batch_bridge | fit_batch_gamma |  |  | scifort_gamma_fit_batch_f64 |  | fit_batch.gamma |
| scifort_fit_batch_bridge | fit_batch_gamma_censored |  |  | scifort_gamma_fit_censored_batch_f64 |  | fit_batch.gamma_censored |
| scifort_fit_batch_bridge | fit_batch_gausshyper |  |  | scifort_gausshyper_fit_batch_f64 |  | fit_batch.gausshyper |
| scifort_fit_batch_bridge | fit_batch_gausshyper_censored |  |  | scifort_gausshyper_fit_censored_batch_f64 |  | fit_batch.gausshyper_censored |
| scifort_fit_batch_bridge | fit_batch_genexpon |  |  | scifort_genexpon_fit_batch_f64 |  | fit_batch.genexpon |
| scifort_fit_batch_bridge | fit_batch_genexpon_censored |  |  | scifort_genexpon_fit_censored_batch_f64 |  | fit_batch.genexpon_censored |
| scifort_fit_batch_bridge | fit_batch_genextreme |  |  | scifort_genextreme_fit_batch_f64 |  | fit_batch.genextreme |
| scifort_fit_batch_bridge | fit_batch_genextreme_censored |  |  | scifort_genextreme_fit_censored_batch_f64 |  | fit_batch.genextreme_censored |
| scifort_fit_batch_bridge | fit_batch_gengamma |  |  | scifort_gengamma_fit_batch_f64 |  | fit_batch.gengamma |
| scifort_fit_batch_bridge | fit_batch_gengamma_censored |  |  | scifort_gengamma_fit_censored_batch_f64 |  | fit_batch.gengamma_censored |
| scifort_fit_batch_bridge | fit_batch_genhalflogistic |  |  | scifort_genhalflogistic_fit_batch_f64 |  | fit_batch.genhalflogistic |
| scifort_fit_batch_bridge | fit_batch_genhalflogistic_censored |  |  | scifort_genhalflogistic_fit_censored_batch_f64 |  | fit_batch.genhalflogistic_censored |
| scifort_fit_batch_bridge | fit_batch_genhyperbolic |  |  | scifort_genhyperbolic_fit_batch_f64 |  | fit_batch.genhyperbolic |
| scifort_fit_batch_bridge | fit_batch_genhyperbolic_censored |  |  | scifort_genhyperbolic_fit_censored_batch_f64 |  | fit_batch.genhyperbolic_censored |
| scifort_fit_batch_bridge | fit_batch_geninvgauss |  |  | scifort_geninvgauss_fit_batch_f64 |  | fit_batch.geninvgauss |
| scifort_fit_batch_bridge | fit_batch_geninvgauss_censored |  |  | scifort_geninvgauss_fit_censored_batch_f64 |  | fit_batch.geninvgauss_censored |
| scifort_fit_batch_bridge | fit_batch_genlogistic |  |  | scifort_genlogistic_fit_batch_f64 |  | fit_batch.genlogistic |
| scifort_fit_batch_bridge | fit_batch_genlogistic_censored |  |  | scifort_genlogistic_fit_censored_batch_f64 |  | fit_batch.genlogistic_censored |
| scifort_fit_batch_bridge | fit_batch_gennorm |  |  | scifort_gennorm_fit_batch_f64 |  | fit_batch.gennorm |
| scifort_fit_batch_bridge | fit_batch_gennorm_censored |  |  | scifort_gennorm_fit_censored_batch_f64 |  | fit_batch.gennorm_censored |
| scifort_fit_batch_bridge | fit_batch_genpareto |  |  | scifort_genpareto_fit_batch_f64 |  | fit_batch.genpareto |
| scifort_fit_batch_bridge | fit_batch_genpareto_censored |  |  | scifort_genpareto_fit_censored_batch_f64 |  | fit_batch.genpareto_censored |
| scifort_fit_batch_bridge | fit_batch_geometric |  |  | scifort_geometric_fit_batch_f64 |  | fit_batch.geometric |
| scifort_fit_batch_bridge | fit_batch_geometric_int |  |  | scifort_geometric_fit_int_batch_f64 |  | fit_batch.geometric_int |
| scifort_fit_batch_bridge | fit_batch_gibrat |  |  | scifort_gibrat_fit_batch_f64 |  | fit_batch.gibrat |
| scifort_fit_batch_bridge | fit_batch_gibrat_censored |  |  | scifort_gibrat_fit_censored_batch_f64 |  | fit_batch.gibrat_censored |
| scifort_fit_batch_bridge | fit_batch_gompertz |  |  | scifort_gompertz_fit_batch_f64 |  | fit_batch.gompertz |
| scifort_fit_batch_bridge | fit_batch_gompertz_censored |  |  | scifort_gompertz_fit_censored_batch_f64 |  | fit_batch.gompertz_censored |
| scifort_fit_batch_bridge | fit_batch_gumbel_l |  |  | scifort_gumbel_l_fit_batch_f64 |  | fit_batch.gumbel_l |
| scifort_fit_batch_bridge | fit_batch_gumbel_l_censored |  |  | scifort_gumbel_l_fit_censored_batch_f64 |  | fit_batch.gumbel_l_censored |
| scifort_fit_batch_bridge | fit_batch_gumbel_r |  |  | scifort_gumbel_r_fit_batch_f64 |  | fit_batch.gumbel_r |
| scifort_fit_batch_bridge | fit_batch_gumbel_r_censored |  |  | scifort_gumbel_r_fit_censored_batch_f64 |  | fit_batch.gumbel_r_censored |
| scifort_fit_batch_bridge | fit_batch_halfcauchy |  |  | scifort_halfcauchy_fit_batch_f64 |  | fit_batch.halfcauchy |
| scifort_fit_batch_bridge | fit_batch_halfcauchy_censored |  |  | scifort_halfcauchy_fit_censored_batch_f64 |  | fit_batch.halfcauchy_censored |
| scifort_fit_batch_bridge | fit_batch_halfgennorm |  |  | scifort_halfgennorm_fit_batch_f64 |  | fit_batch.halfgennorm |
| scifort_fit_batch_bridge | fit_batch_halfgennorm_censored |  |  | scifort_halfgennorm_fit_censored_batch_f64 |  | fit_batch.halfgennorm_censored |
| scifort_fit_batch_bridge | fit_batch_halflogistic |  |  | scifort_halflogistic_fit_batch_f64 |  | fit_batch.halflogistic |
| scifort_fit_batch_bridge | fit_batch_halflogistic_censored |  |  | scifort_halflogistic_fit_censored_batch_f64 |  | fit_batch.halflogistic_censored |
| scifort_fit_batch_bridge | fit_batch_halfnorm |  |  | scifort_halfnorm_fit_batch_f64 |  | fit_batch.halfnorm |
| scifort_fit_batch_bridge | fit_batch_halfnorm_censored |  |  | scifort_halfnorm_fit_censored_batch_f64 |  | fit_batch.halfnorm_censored |
| scifort_fit_batch_bridge | fit_batch_hypergeom |  |  | scifort_hypergeom_fit_batch_f64 |  | fit_batch.hypergeom |
| scifort_fit_batch_bridge | fit_batch_hypergeom_int |  |  | scifort_hypergeom_fit_int_batch_f64 |  | fit_batch.hypergeom_int |
| scifort_fit_batch_bridge | fit_batch_hypsecant |  |  | scifort_hypsecant_fit_batch_f64 |  | fit_batch.hypsecant |
| scifort_fit_batch_bridge | fit_batch_hypsecant_censored |  |  | scifort_hypsecant_fit_censored_batch_f64 |  | fit_batch.hypsecant_censored |
| scifort_fit_batch_bridge | fit_batch_invgamma |  |  | scifort_invgamma_fit_batch_f64 |  | fit_batch.invgamma |
| scifort_fit_batch_bridge | fit_batch_invgamma_censored |  |  | scifort_invgamma_fit_censored_batch_f64 |  | fit_batch.invgamma_censored |
| scifort_fit_batch_bridge | fit_batch_invgauss |  |  | scifort_invgauss_fit_batch_f64 |  | fit_batch.invgauss |
| scifort_fit_batch_bridge | fit_batch_invgauss_censored |  |  | scifort_invgauss_fit_censored_batch_f64 |  | fit_batch.invgauss_censored |
| scifort_fit_batch_bridge | fit_batch_invweibull |  |  | scifort_invweibull_fit_batch_f64 |  | fit_batch.invweibull |
| scifort_fit_batch_bridge | fit_batch_invweibull_censored |  |  | scifort_invweibull_fit_censored_batch_f64 |  | fit_batch.invweibull_censored |
| scifort_fit_batch_bridge | fit_batch_irwinhall |  |  | scifort_irwinhall_fit_batch_f64 |  | fit_batch.irwinhall |
| scifort_fit_batch_bridge | fit_batch_irwinhall_censored |  |  | scifort_irwinhall_fit_censored_batch_f64 |  | fit_batch.irwinhall_censored |
| scifort_fit_batch_bridge | fit_batch_jf_skew_t |  |  | scifort_jf_skew_t_fit_batch_f64 |  | fit_batch.jf_skew_t |
| scifort_fit_batch_bridge | fit_batch_jf_skew_t_censored |  |  | scifort_jf_skew_t_fit_censored_batch_f64 |  | fit_batch.jf_skew_t_censored |
| scifort_fit_batch_bridge | fit_batch_johnsonsb |  |  | scifort_johnsonsb_fit_batch_f64 |  | fit_batch.johnsonsb |
| scifort_fit_batch_bridge | fit_batch_johnsonsb_censored |  |  | scifort_johnsonsb_fit_censored_batch_f64 |  | fit_batch.johnsonsb_censored |
| scifort_fit_batch_bridge | fit_batch_johnsonsu |  |  | scifort_johnsonsu_fit_batch_f64 |  | fit_batch.johnsonsu |
| scifort_fit_batch_bridge | fit_batch_johnsonsu_censored |  |  | scifort_johnsonsu_fit_censored_batch_f64 |  | fit_batch.johnsonsu_censored |
| scifort_fit_batch_bridge | fit_batch_kappa3 |  |  | scifort_kappa3_fit_batch_f64 |  | fit_batch.kappa3 |
| scifort_fit_batch_bridge | fit_batch_kappa3_censored |  |  | scifort_kappa3_fit_censored_batch_f64 |  | fit_batch.kappa3_censored |
| scifort_fit_batch_bridge | fit_batch_kappa4 |  |  | scifort_kappa4_fit_batch_f64 |  | fit_batch.kappa4 |
| scifort_fit_batch_bridge | fit_batch_kappa4_censored |  |  | scifort_kappa4_fit_censored_batch_f64 |  | fit_batch.kappa4_censored |
| scifort_fit_batch_bridge | fit_batch_ksone |  |  | scifort_ksone_fit_batch_f64 |  | fit_batch.ksone |
| scifort_fit_batch_bridge | fit_batch_ksone_censored |  |  | scifort_ksone_fit_censored_batch_f64 |  | fit_batch.ksone_censored |
| scifort_fit_batch_bridge | fit_batch_kstwo |  |  | scifort_kstwo_fit_batch_f64 |  | fit_batch.kstwo |
| scifort_fit_batch_bridge | fit_batch_kstwo_censored |  |  | scifort_kstwo_fit_censored_batch_f64 |  | fit_batch.kstwo_censored |
| scifort_fit_batch_bridge | fit_batch_kstwobign |  |  | scifort_kstwobign_fit_batch_f64 |  | fit_batch.kstwobign |
| scifort_fit_batch_bridge | fit_batch_kstwobign_censored |  |  | scifort_kstwobign_fit_censored_batch_f64 |  | fit_batch.kstwobign_censored |
| scifort_fit_batch_bridge | fit_batch_landau |  |  | scifort_landau_fit_batch_f64 |  | fit_batch.landau |
| scifort_fit_batch_bridge | fit_batch_landau_censored |  |  | scifort_landau_fit_censored_batch_f64 |  | fit_batch.landau_censored |
| scifort_fit_batch_bridge | fit_batch_laplace |  |  | scifort_laplace_fit_batch_f64 |  | fit_batch.laplace |
| scifort_fit_batch_bridge | fit_batch_laplace_asymmetric |  |  | scifort_laplace_asymmetric_fit_batch_f64 |  | fit_batch.laplace_asymmetric |
| scifort_fit_batch_bridge | fit_batch_laplace_asymmetric_censored |  |  | scifort_laplace_asymmetric_fit_censored_batch_f64 |  | fit_batch.laplace_asymmetric_censored |
| scifort_fit_batch_bridge | fit_batch_laplace_censored |  |  | scifort_laplace_fit_censored_batch_f64 |  | fit_batch.laplace_censored |
| scifort_fit_batch_bridge | fit_batch_levy |  |  | scifort_levy_fit_batch_f64 |  | fit_batch.levy |
| scifort_fit_batch_bridge | fit_batch_levy_censored |  |  | scifort_levy_fit_censored_batch_f64 |  | fit_batch.levy_censored |
| scifort_fit_batch_bridge | fit_batch_levy_l |  |  | scifort_levy_l_fit_batch_f64 |  | fit_batch.levy_l |
| scifort_fit_batch_bridge | fit_batch_levy_l_censored |  |  | scifort_levy_l_fit_censored_batch_f64 |  | fit_batch.levy_l_censored |
| scifort_fit_batch_bridge | fit_batch_levy_stable |  |  | scifort_levy_stable_fit_batch_f64 |  | fit_batch.levy_stable |
| scifort_fit_batch_bridge | fit_batch_levy_stable_censored |  |  | scifort_levy_stable_fit_censored_batch_f64 |  | fit_batch.levy_stable_censored |
| scifort_fit_batch_bridge | fit_batch_loggamma |  |  | scifort_loggamma_fit_batch_f64 |  | fit_batch.loggamma |
| scifort_fit_batch_bridge | fit_batch_loggamma_censored |  |  | scifort_loggamma_fit_censored_batch_f64 |  | fit_batch.loggamma_censored |
| scifort_fit_batch_bridge | fit_batch_logistic |  |  | scifort_logistic_fit_batch_f64 |  | fit_batch.logistic |
| scifort_fit_batch_bridge | fit_batch_logistic_censored |  |  | scifort_logistic_fit_censored_batch_f64 |  | fit_batch.logistic_censored |
| scifort_fit_batch_bridge | fit_batch_loglaplace |  |  | scifort_loglaplace_fit_batch_f64 |  | fit_batch.loglaplace |
| scifort_fit_batch_bridge | fit_batch_loglaplace_censored |  |  | scifort_loglaplace_fit_censored_batch_f64 |  | fit_batch.loglaplace_censored |
| scifort_fit_batch_bridge | fit_batch_lognormal |  |  | scifort_lognormal_fit_batch_f64 |  | fit_batch.lognormal |
| scifort_fit_batch_bridge | fit_batch_lognormal_censored |  |  | scifort_lognormal_fit_censored_batch_f64 |  | fit_batch.lognormal_censored |
| scifort_fit_batch_bridge | fit_batch_logser |  |  | scifort_logser_fit_batch_f64 |  | fit_batch.logser |
| scifort_fit_batch_bridge | fit_batch_logser_int |  |  | scifort_logser_fit_int_batch_f64 |  | fit_batch.logser_int |
| scifort_fit_batch_bridge | fit_batch_loguniform |  |  | scifort_loguniform_fit_batch_f64 |  | fit_batch.loguniform |
| scifort_fit_batch_bridge | fit_batch_loguniform_censored |  |  | scifort_loguniform_fit_censored_batch_f64 |  | fit_batch.loguniform_censored |
| scifort_fit_batch_bridge | fit_batch_lomax |  |  | scifort_lomax_fit_batch_f64 |  | fit_batch.lomax |
| scifort_fit_batch_bridge | fit_batch_lomax_censored |  |  | scifort_lomax_fit_censored_batch_f64 |  | fit_batch.lomax_censored |
| scifort_fit_batch_bridge | fit_batch_maxwell |  |  | scifort_maxwell_fit_batch_f64 |  | fit_batch.maxwell |
| scifort_fit_batch_bridge | fit_batch_maxwell_censored |  |  | scifort_maxwell_fit_censored_batch_f64 |  | fit_batch.maxwell_censored |
| scifort_fit_batch_bridge | fit_batch_mielke |  |  | scifort_mielke_fit_batch_f64 |  | fit_batch.mielke |
| scifort_fit_batch_bridge | fit_batch_mielke_censored |  |  | scifort_mielke_fit_censored_batch_f64 |  | fit_batch.mielke_censored |
| scifort_fit_batch_bridge | fit_batch_moyal |  |  | scifort_moyal_fit_batch_f64 |  | fit_batch.moyal |
| scifort_fit_batch_bridge | fit_batch_moyal_censored |  |  | scifort_moyal_fit_censored_batch_f64 |  | fit_batch.moyal_censored |
| scifort_fit_batch_bridge | fit_batch_nakagami |  |  | scifort_nakagami_fit_batch_f64 |  | fit_batch.nakagami |
| scifort_fit_batch_bridge | fit_batch_nakagami_censored |  |  | scifort_nakagami_fit_censored_batch_f64 |  | fit_batch.nakagami_censored |
| scifort_fit_batch_bridge | fit_batch_ncf |  |  | scifort_ncf_fit_batch_f64 |  | fit_batch.ncf |
| scifort_fit_batch_bridge | fit_batch_ncf_censored |  |  | scifort_ncf_fit_censored_batch_f64 |  | fit_batch.ncf_censored |
| scifort_fit_batch_bridge | fit_batch_nchypergeom_fisher |  |  | scifort_nchypergeom_fisher_fit_batch_f64 |  | fit_batch.nchypergeom_fisher |
| scifort_fit_batch_bridge | fit_batch_nchypergeom_fisher_int |  |  | scifort_nchypergeom_fisher_fit_int_batch_f64 |  | fit_batch.nchypergeom_fisher_int |
| scifort_fit_batch_bridge | fit_batch_nchypergeom_wallenius |  |  | scifort_nchypergeom_wallenius_fit_batch_f64 |  | fit_batch.nchypergeom_wallenius |
| scifort_fit_batch_bridge | fit_batch_nchypergeom_wallenius_int |  |  | scifort_nchypergeom_wallenius_fit_int_batch_f64 |  | fit_batch.nchypergeom_wallenius_int |
| scifort_fit_batch_bridge | fit_batch_nct |  |  | scifort_nct_fit_batch_f64 |  | fit_batch.nct |
| scifort_fit_batch_bridge | fit_batch_nct_censored |  |  | scifort_nct_fit_censored_batch_f64 |  | fit_batch.nct_censored |
| scifort_fit_batch_bridge | fit_batch_ncx2 |  |  | scifort_ncx2_fit_batch_f64 |  | fit_batch.ncx2 |
| scifort_fit_batch_bridge | fit_batch_ncx2_censored |  |  | scifort_ncx2_fit_censored_batch_f64 |  | fit_batch.ncx2_censored |
| scifort_fit_batch_bridge | fit_batch_negative_binomial |  |  | scifort_negative_binomial_fit_batch_f64 |  | fit_batch.negative_binomial |
| scifort_fit_batch_bridge | fit_batch_negative_binomial_int |  |  | scifort_negative_binomial_fit_int_batch_f64 |  | fit_batch.negative_binomial_int |
| scifort_fit_batch_bridge | fit_batch_nhypergeom |  |  | scifort_nhypergeom_fit_batch_f64 |  | fit_batch.nhypergeom |
| scifort_fit_batch_bridge | fit_batch_nhypergeom_int |  |  | scifort_nhypergeom_fit_int_batch_f64 |  | fit_batch.nhypergeom_int |
| scifort_fit_batch_bridge | fit_batch_normal |  |  | scifort_normal_fit_batch_f64 |  | fit_batch.normal |
| scifort_fit_batch_bridge | fit_batch_normal_censored |  |  | scifort_normal_fit_censored_batch_f64 |  | fit_batch.normal_censored |
| scifort_fit_batch_bridge | fit_batch_norminvgauss |  |  | scifort_norminvgauss_fit_batch_f64 |  | fit_batch.norminvgauss |
| scifort_fit_batch_bridge | fit_batch_norminvgauss_censored |  |  | scifort_norminvgauss_fit_censored_batch_f64 |  | fit_batch.norminvgauss_censored |
| scifort_fit_batch_bridge | fit_batch_pareto |  |  | scifort_pareto_fit_batch_f64 |  | fit_batch.pareto |
| scifort_fit_batch_bridge | fit_batch_pareto_censored |  |  | scifort_pareto_fit_censored_batch_f64 |  | fit_batch.pareto_censored |
| scifort_fit_batch_bridge | fit_batch_pearson3 |  |  | scifort_pearson3_fit_batch_f64 |  | fit_batch.pearson3 |
| scifort_fit_batch_bridge | fit_batch_pearson3_censored |  |  | scifort_pearson3_fit_censored_batch_f64 |  | fit_batch.pearson3_censored |
| scifort_fit_batch_bridge | fit_batch_planck |  |  | scifort_planck_fit_batch_f64 |  | fit_batch.planck |
| scifort_fit_batch_bridge | fit_batch_planck_int |  |  | scifort_planck_fit_int_batch_f64 |  | fit_batch.planck_int |
| scifort_fit_batch_bridge | fit_batch_poisson |  |  | scifort_poisson_fit_batch_f64 |  | fit_batch.poisson |
| scifort_fit_batch_bridge | fit_batch_poisson_binom |  |  | scifort_poisson_binom_fit_batch_f64 |  | fit_batch.poisson_binom |
| scifort_fit_batch_bridge | fit_batch_poisson_binom_int |  |  | scifort_poisson_binom_fit_int_batch_f64 |  | fit_batch.poisson_binom_int |
| scifort_fit_batch_bridge | fit_batch_poisson_int |  |  | scifort_poisson_fit_int_batch_f64 |  | fit_batch.poisson_int |
| scifort_fit_batch_bridge | fit_batch_powerlaw |  |  | scifort_powerlaw_fit_batch_f64 |  | fit_batch.powerlaw |
| scifort_fit_batch_bridge | fit_batch_powerlaw_censored |  |  | scifort_powerlaw_fit_censored_batch_f64 |  | fit_batch.powerlaw_censored |
| scifort_fit_batch_bridge | fit_batch_powerlognorm |  |  | scifort_powerlognorm_fit_batch_f64 |  | fit_batch.powerlognorm |
| scifort_fit_batch_bridge | fit_batch_powerlognorm_censored |  |  | scifort_powerlognorm_fit_censored_batch_f64 |  | fit_batch.powerlognorm_censored |
| scifort_fit_batch_bridge | fit_batch_powernorm |  |  | scifort_powernorm_fit_batch_f64 |  | fit_batch.powernorm |
| scifort_fit_batch_bridge | fit_batch_powernorm_censored |  |  | scifort_powernorm_fit_censored_batch_f64 |  | fit_batch.powernorm_censored |
| scifort_fit_batch_bridge | fit_batch_randint |  |  | scifort_randint_fit_batch_f64 |  | fit_batch.randint |
| scifort_fit_batch_bridge | fit_batch_randint_int |  |  | scifort_randint_fit_int_batch_f64 |  | fit_batch.randint_int |
| scifort_fit_batch_bridge | fit_batch_rayleigh |  |  | scifort_rayleigh_fit_batch_f64 |  | fit_batch.rayleigh |
| scifort_fit_batch_bridge | fit_batch_rayleigh_censored |  |  | scifort_rayleigh_fit_censored_batch_f64 |  | fit_batch.rayleigh_censored |
| scifort_fit_batch_bridge | fit_batch_rdist |  |  | scifort_rdist_fit_batch_f64 |  | fit_batch.rdist |
| scifort_fit_batch_bridge | fit_batch_rdist_censored |  |  | scifort_rdist_fit_censored_batch_f64 |  | fit_batch.rdist_censored |
| scifort_fit_batch_bridge | fit_batch_recipinvgauss |  |  | scifort_recipinvgauss_fit_batch_f64 |  | fit_batch.recipinvgauss |
| scifort_fit_batch_bridge | fit_batch_recipinvgauss_censored |  |  | scifort_recipinvgauss_fit_censored_batch_f64 |  | fit_batch.recipinvgauss_censored |
| scifort_fit_batch_bridge | fit_batch_rel_breitwigner |  |  | scifort_rel_breitwigner_fit_batch_f64 |  | fit_batch.rel_breitwigner |
| scifort_fit_batch_bridge | fit_batch_rel_breitwigner_censored |  |  | scifort_rel_breitwigner_fit_censored_batch_f64 |  | fit_batch.rel_breitwigner_censored |
| scifort_fit_batch_bridge | fit_batch_rice |  |  | scifort_rice_fit_batch_f64 |  | fit_batch.rice |
| scifort_fit_batch_bridge | fit_batch_rice_censored |  |  | scifort_rice_fit_censored_batch_f64 |  | fit_batch.rice_censored |
| scifort_fit_batch_bridge | fit_batch_semicircular |  |  | scifort_semicircular_fit_batch_f64 |  | fit_batch.semicircular |
| scifort_fit_batch_bridge | fit_batch_semicircular_censored |  |  | scifort_semicircular_fit_censored_batch_f64 |  | fit_batch.semicircular_censored |
| scifort_fit_batch_bridge | fit_batch_skellam |  |  | scifort_skellam_fit_batch_f64 |  | fit_batch.skellam |
| scifort_fit_batch_bridge | fit_batch_skellam_int |  |  | scifort_skellam_fit_int_batch_f64 |  | fit_batch.skellam_int |
| scifort_fit_batch_bridge | fit_batch_skewcauchy |  |  | scifort_skewcauchy_fit_batch_f64 |  | fit_batch.skewcauchy |
| scifort_fit_batch_bridge | fit_batch_skewcauchy_censored |  |  | scifort_skewcauchy_fit_censored_batch_f64 |  | fit_batch.skewcauchy_censored |
| scifort_fit_batch_bridge | fit_batch_skewnorm |  |  | scifort_skewnorm_fit_batch_f64 |  | fit_batch.skewnorm |
| scifort_fit_batch_bridge | fit_batch_skewnorm_censored |  |  | scifort_skewnorm_fit_censored_batch_f64 |  | fit_batch.skewnorm_censored |
| scifort_fit_batch_bridge | fit_batch_studentized_range |  |  | scifort_studentized_range_fit_batch_f64 |  | fit_batch.studentized_range |
| scifort_fit_batch_bridge | fit_batch_studentized_range_censored |  |  | scifort_studentized_range_fit_censored_batch_f64 |  | fit_batch.studentized_range_censored |
| scifort_fit_batch_bridge | fit_batch_t |  |  | scifort_t_fit_batch_f64 |  | fit_batch.t |
| scifort_fit_batch_bridge | fit_batch_t_censored |  |  | scifort_t_fit_censored_batch_f64 |  | fit_batch.t_censored |
| scifort_fit_batch_bridge | fit_batch_trapezoid |  |  | scifort_trapezoid_fit_batch_f64 |  | fit_batch.trapezoid |
| scifort_fit_batch_bridge | fit_batch_trapezoid_censored |  |  | scifort_trapezoid_fit_censored_batch_f64 |  | fit_batch.trapezoid_censored |
| scifort_fit_batch_bridge | fit_batch_triang |  |  | scifort_triang_fit_batch_f64 |  | fit_batch.triang |
| scifort_fit_batch_bridge | fit_batch_triang_censored |  |  | scifort_triang_fit_censored_batch_f64 |  | fit_batch.triang_censored |
| scifort_fit_batch_bridge | fit_batch_truncexpon |  |  | scifort_truncexpon_fit_batch_f64 |  | fit_batch.truncexpon |
| scifort_fit_batch_bridge | fit_batch_truncexpon_censored |  |  | scifort_truncexpon_fit_censored_batch_f64 |  | fit_batch.truncexpon_censored |
| scifort_fit_batch_bridge | fit_batch_truncnorm |  |  | scifort_truncnorm_fit_batch_f64 |  | fit_batch.truncnorm |
| scifort_fit_batch_bridge | fit_batch_truncnorm_censored |  |  | scifort_truncnorm_fit_censored_batch_f64 |  | fit_batch.truncnorm_censored |
| scifort_fit_batch_bridge | fit_batch_truncpareto |  |  | scifort_truncpareto_fit_batch_f64 |  | fit_batch.truncpareto |
| scifort_fit_batch_bridge | fit_batch_truncpareto_censored |  |  | scifort_truncpareto_fit_censored_batch_f64 |  | fit_batch.truncpareto_censored |
| scifort_fit_batch_bridge | fit_batch_truncweibull_min |  |  | scifort_truncweibull_min_fit_batch_f64 |  | fit_batch.truncweibull_min |
| scifort_fit_batch_bridge | fit_batch_truncweibull_min_censored |  |  | scifort_truncweibull_min_fit_censored_batch_f64 |  | fit_batch.truncweibull_min_censored |
| scifort_fit_batch_bridge | fit_batch_tukeylambda |  |  | scifort_tukeylambda_fit_batch_f64 |  | fit_batch.tukeylambda |
| scifort_fit_batch_bridge | fit_batch_tukeylambda_censored |  |  | scifort_tukeylambda_fit_censored_batch_f64 |  | fit_batch.tukeylambda_censored |
| scifort_fit_batch_bridge | fit_batch_uniform |  |  | scifort_uniform_fit_batch_f64 |  | fit_batch.uniform |
| scifort_fit_batch_bridge | fit_batch_uniform_censored |  |  | scifort_uniform_fit_censored_batch_f64 |  | fit_batch.uniform_censored |
| scifort_fit_batch_bridge | fit_batch_vonmises |  |  | scifort_vonmises_fit_batch_f64 |  | fit_batch.vonmises |
| scifort_fit_batch_bridge | fit_batch_vonmises_censored |  |  | scifort_vonmises_fit_censored_batch_f64 |  | fit_batch.vonmises_censored |
| scifort_fit_batch_bridge | fit_batch_vonmises_line |  |  | scifort_vonmises_line_fit_batch_f64 |  | fit_batch.vonmises_line |
| scifort_fit_batch_bridge | fit_batch_vonmises_line_censored |  |  | scifort_vonmises_line_fit_censored_batch_f64 |  | fit_batch.vonmises_line_censored |
| scifort_fit_batch_bridge | fit_batch_wald |  |  | scifort_wald_fit_batch_f64 |  | fit_batch.wald |
| scifort_fit_batch_bridge | fit_batch_wald_censored |  |  | scifort_wald_fit_censored_batch_f64 |  | fit_batch.wald_censored |
| scifort_fit_batch_bridge | fit_batch_weibull |  |  | scifort_weibull_fit_batch_f64 |  | fit_batch.weibull |
| scifort_fit_batch_bridge | fit_batch_weibull_censored |  |  | scifort_weibull_fit_censored_batch_f64 |  | fit_batch.weibull_censored |
| scifort_fit_batch_bridge | fit_batch_weibull_max |  |  | scifort_weibull_max_fit_batch_f64 |  | fit_batch.weibull_max |
| scifort_fit_batch_bridge | fit_batch_weibull_max_censored |  |  | scifort_weibull_max_fit_censored_batch_f64 |  | fit_batch.weibull_max_censored |
| scifort_fit_batch_bridge | fit_batch_wrapcauchy |  |  | scifort_wrapcauchy_fit_batch_f64 |  | fit_batch.wrapcauchy |
| scifort_fit_batch_bridge | fit_batch_wrapcauchy_censored |  |  | scifort_wrapcauchy_fit_censored_batch_f64 |  | fit_batch.wrapcauchy_censored |
| scifort_fit_batch_bridge | fit_batch_yulesimon |  |  | scifort_yulesimon_fit_batch_f64 |  | fit_batch.yulesimon |
| scifort_fit_batch_bridge | fit_batch_yulesimon_int |  |  | scifort_yulesimon_fit_int_batch_f64 |  | fit_batch.yulesimon_int |
| scifort_fit_batch_bridge | fit_batch_zipf |  |  | scifort_zipf_fit_batch_f64 |  | fit_batch.zipf |
| scifort_fit_batch_bridge | fit_batch_zipf_int |  |  | scifort_zipf_fit_int_batch_f64 |  | fit_batch.zipf_int |
| scifort_fit_batch_bridge | fit_batch_zipfian |  |  | scifort_zipfian_fit_batch_f64 |  | fit_batch.zipfian |
| scifort_fit_batch_bridge | fit_batch_zipfian_int |  |  | scifort_zipfian_fit_int_batch_f64 |  | fit_batch.zipfian_int |
| scifort_fit_bridge | fit_alpha |  |  | scifort_alpha_fit_f64 |  | fit_bridge.alpha |
| scifort_fit_bridge | fit_alpha_censored |  |  | scifort_alpha_fit_censored_f64 |  | fit_bridge.alpha_censored |
| scifort_fit_bridge | fit_anglit |  |  | scifort_anglit_fit_f64 |  | fit_bridge.anglit |
| scifort_fit_bridge | fit_anglit_censored |  |  | scifort_anglit_fit_censored_f64 |  | fit_bridge.anglit_censored |
| scifort_fit_bridge | fit_arcsine |  |  | scifort_arcsine_fit_f64 |  | fit_bridge.arcsine |
| scifort_fit_bridge | fit_arcsine_censored |  |  | scifort_arcsine_fit_censored_f64 |  | fit_bridge.arcsine_censored |
| scifort_fit_bridge | fit_argus |  |  | scifort_argus_fit_f64 |  | fit_bridge.argus |
| scifort_fit_bridge | fit_argus_censored |  |  | scifort_argus_fit_censored_f64 |  | fit_bridge.argus_censored |
| scifort_fit_bridge | fit_bernoulli |  |  | scifort_bernoulli_fit_f64 |  | fit_bridge.bernoulli |
| scifort_fit_bridge | fit_bernoulli_int |  |  | scifort_bernoulli_fit_int_f64 |  | fit_bridge.bernoulli_int |
| scifort_fit_bridge | fit_beta |  |  | scifort_beta_fit_f64 |  | fit_bridge.beta |
| scifort_fit_bridge | fit_beta_censored |  |  | scifort_beta_fit_censored_f64 |  | fit_bridge.beta_censored |
| scifort_fit_bridge | fit_betabinom |  |  | scifort_betabinom_fit_f64 |  | fit_bridge.betabinom |
| scifort_fit_bridge | fit_betabinom_int |  |  | scifort_betabinom_fit_int_f64 |  | fit_bridge.betabinom_int |
| scifort_fit_bridge | fit_betanbinom |  |  | scifort_betanbinom_fit_f64 |  | fit_bridge.betanbinom |
| scifort_fit_bridge | fit_betanbinom_int |  |  | scifort_betanbinom_fit_int_f64 |  | fit_bridge.betanbinom_int |
| scifort_fit_bridge | fit_betaprime |  |  | scifort_betaprime_fit_f64 |  | fit_bridge.betaprime |
| scifort_fit_bridge | fit_betaprime_censored |  |  | scifort_betaprime_fit_censored_f64 |  | fit_bridge.betaprime_censored |
| scifort_fit_bridge | fit_binomial |  |  | scifort_binomial_fit_f64 |  | fit_bridge.binomial |
| scifort_fit_bridge | fit_binomial_int |  |  | scifort_binomial_fit_int_f64 |  | fit_bridge.binomial_int |
| scifort_fit_bridge | fit_boltzmann |  |  | scifort_boltzmann_fit_f64 |  | fit_bridge.boltzmann |
| scifort_fit_bridge | fit_boltzmann_int |  |  | scifort_boltzmann_fit_int_f64 |  | fit_bridge.boltzmann_int |
| scifort_fit_bridge | fit_bradford |  |  | scifort_bradford_fit_f64 |  | fit_bridge.bradford |
| scifort_fit_bridge | fit_bradford_censored |  |  | scifort_bradford_fit_censored_f64 |  | fit_bridge.bradford_censored |
| scifort_fit_bridge | fit_burr |  |  | scifort_burr_fit_f64 |  | fit_bridge.burr |
| scifort_fit_bridge | fit_burr12 |  |  | scifort_burr12_fit_f64 |  | fit_bridge.burr12 |
| scifort_fit_bridge | fit_burr12_censored |  |  | scifort_burr12_fit_censored_f64 |  | fit_bridge.burr12_censored |
| scifort_fit_bridge | fit_burr_censored |  |  | scifort_burr_fit_censored_f64 |  | fit_bridge.burr_censored |
| scifort_fit_bridge | fit_cauchy |  |  | scifort_cauchy_fit_f64 |  | fit_bridge.cauchy |
| scifort_fit_bridge | fit_cauchy_censored |  |  | scifort_cauchy_fit_censored_f64 |  | fit_bridge.cauchy_censored |
| scifort_fit_bridge | fit_chi |  |  | scifort_chi_fit_f64 |  | fit_bridge.chi |
| scifort_fit_bridge | fit_chi2 |  |  | scifort_chi2_fit_f64 |  | fit_bridge.chi2 |
| scifort_fit_bridge | fit_chi2_censored |  |  | scifort_chi2_fit_censored_f64 |  | fit_bridge.chi2_censored |
| scifort_fit_bridge | fit_chi_censored |  |  | scifort_chi_fit_censored_f64 |  | fit_bridge.chi_censored |
| scifort_fit_bridge | fit_cosine |  |  | scifort_cosine_fit_f64 |  | fit_bridge.cosine |
| scifort_fit_bridge | fit_cosine_censored |  |  | scifort_cosine_fit_censored_f64 |  | fit_bridge.cosine_censored |
| scifort_fit_bridge | fit_crystalball |  |  | scifort_crystalball_fit_f64 |  | fit_bridge.crystalball |
| scifort_fit_bridge | fit_crystalball_censored |  |  | scifort_crystalball_fit_censored_f64 |  | fit_bridge.crystalball_censored |
| scifort_fit_bridge | fit_dgamma |  |  | scifort_dgamma_fit_f64 |  | fit_bridge.dgamma |
| scifort_fit_bridge | fit_dgamma_censored |  |  | scifort_dgamma_fit_censored_f64 |  | fit_bridge.dgamma_censored |
| scifort_fit_bridge | fit_dlaplace |  |  | scifort_dlaplace_fit_f64 |  | fit_bridge.dlaplace |
| scifort_fit_bridge | fit_dlaplace_int |  |  | scifort_dlaplace_fit_int_f64 |  | fit_bridge.dlaplace_int |
| scifort_fit_bridge | fit_dpareto_lognorm |  |  | scifort_dpareto_lognorm_fit_f64 |  | fit_bridge.dpareto_lognorm |
| scifort_fit_bridge | fit_dpareto_lognorm_censored |  |  | scifort_dpareto_lognorm_fit_censored_f64 |  | fit_bridge.dpareto_lognorm_censored |
| scifort_fit_bridge | fit_dweibull |  |  | scifort_dweibull_fit_f64 |  | fit_bridge.dweibull |
| scifort_fit_bridge | fit_dweibull_censored |  |  | scifort_dweibull_fit_censored_f64 |  | fit_bridge.dweibull_censored |
| scifort_fit_bridge | fit_erlang |  |  | scifort_erlang_fit_f64 |  | fit_bridge.erlang |
| scifort_fit_bridge | fit_erlang_censored |  |  | scifort_erlang_fit_censored_f64 |  | fit_bridge.erlang_censored |
| scifort_fit_bridge | fit_exponential |  |  | scifort_exponential_fit_f64 |  | fit_bridge.exponential |
| scifort_fit_bridge | fit_exponential_censored |  |  | scifort_exponential_fit_censored_f64 |  | fit_bridge.exponential_censored |
| scifort_fit_bridge | fit_exponnorm |  |  | scifort_exponnorm_fit_f64 |  | fit_bridge.exponnorm |
| scifort_fit_bridge | fit_exponnorm_censored |  |  | scifort_exponnorm_fit_censored_f64 |  | fit_bridge.exponnorm_censored |
| scifort_fit_bridge | fit_exponpow |  |  | scifort_exponpow_fit_f64 |  | fit_bridge.exponpow |
| scifort_fit_bridge | fit_exponpow_censored |  |  | scifort_exponpow_fit_censored_f64 |  | fit_bridge.exponpow_censored |
| scifort_fit_bridge | fit_exponweib |  |  | scifort_exponweib_fit_f64 |  | fit_bridge.exponweib |
| scifort_fit_bridge | fit_exponweib_censored |  |  | scifort_exponweib_fit_censored_f64 |  | fit_bridge.exponweib_censored |
| scifort_fit_bridge | fit_f |  |  | scifort_f_fit_f64 |  | fit_bridge.f |
| scifort_fit_bridge | fit_f_censored |  |  | scifort_f_fit_censored_f64 |  | fit_bridge.f_censored |
| scifort_fit_bridge | fit_fatiguelife |  |  | scifort_fatiguelife_fit_f64 |  | fit_bridge.fatiguelife |
| scifort_fit_bridge | fit_fatiguelife_censored |  |  | scifort_fatiguelife_fit_censored_f64 |  | fit_bridge.fatiguelife_censored |
| scifort_fit_bridge | fit_fisk |  |  | scifort_fisk_fit_f64 |  | fit_bridge.fisk |
| scifort_fit_bridge | fit_fisk_censored |  |  | scifort_fisk_fit_censored_f64 |  | fit_bridge.fisk_censored |
| scifort_fit_bridge | fit_foldcauchy |  |  | scifort_foldcauchy_fit_f64 |  | fit_bridge.foldcauchy |
| scifort_fit_bridge | fit_foldcauchy_censored |  |  | scifort_foldcauchy_fit_censored_f64 |  | fit_bridge.foldcauchy_censored |
| scifort_fit_bridge | fit_foldnorm |  |  | scifort_foldnorm_fit_f64 |  | fit_bridge.foldnorm |
| scifort_fit_bridge | fit_foldnorm_censored |  |  | scifort_foldnorm_fit_censored_f64 |  | fit_bridge.foldnorm_censored |
| scifort_fit_bridge | fit_gamma |  |  | scifort_gamma_fit_f64 |  | fit_bridge.gamma |
| scifort_fit_bridge | fit_gamma_censored |  |  | scifort_gamma_fit_censored_f64 |  | fit_bridge.gamma_censored |
| scifort_fit_bridge | fit_gausshyper |  |  | scifort_gausshyper_fit_f64 |  | fit_bridge.gausshyper |
| scifort_fit_bridge | fit_gausshyper_censored |  |  | scifort_gausshyper_fit_censored_f64 |  | fit_bridge.gausshyper_censored |
| scifort_fit_bridge | fit_genexpon |  |  | scifort_genexpon_fit_f64 |  | fit_bridge.genexpon |
| scifort_fit_bridge | fit_genexpon_censored |  |  | scifort_genexpon_fit_censored_f64 |  | fit_bridge.genexpon_censored |
| scifort_fit_bridge | fit_genextreme |  |  | scifort_genextreme_fit_f64 |  | fit_bridge.genextreme |
| scifort_fit_bridge | fit_genextreme_censored |  |  | scifort_genextreme_fit_censored_f64 |  | fit_bridge.genextreme_censored |
| scifort_fit_bridge | fit_gengamma |  |  | scifort_gengamma_fit_f64 |  | fit_bridge.gengamma |
| scifort_fit_bridge | fit_gengamma_censored |  |  | scifort_gengamma_fit_censored_f64 |  | fit_bridge.gengamma_censored |
| scifort_fit_bridge | fit_genhalflogistic |  |  | scifort_genhalflogistic_fit_f64 |  | fit_bridge.genhalflogistic |
| scifort_fit_bridge | fit_genhalflogistic_censored |  |  | scifort_genhalflogistic_fit_censored_f64 |  | fit_bridge.genhalflogistic_censored |
| scifort_fit_bridge | fit_genhyperbolic |  |  | scifort_genhyperbolic_fit_f64 |  | fit_bridge.genhyperbolic |
| scifort_fit_bridge | fit_genhyperbolic_censored |  |  | scifort_genhyperbolic_fit_censored_f64 |  | fit_bridge.genhyperbolic_censored |
| scifort_fit_bridge | fit_geninvgauss |  |  | scifort_geninvgauss_fit_f64 |  | fit_bridge.geninvgauss |
| scifort_fit_bridge | fit_geninvgauss_censored |  |  | scifort_geninvgauss_fit_censored_f64 |  | fit_bridge.geninvgauss_censored |
| scifort_fit_bridge | fit_genlogistic |  |  | scifort_genlogistic_fit_f64 |  | fit_bridge.genlogistic |
| scifort_fit_bridge | fit_genlogistic_censored |  |  | scifort_genlogistic_fit_censored_f64 |  | fit_bridge.genlogistic_censored |
| scifort_fit_bridge | fit_gennorm |  |  | scifort_gennorm_fit_f64 |  | fit_bridge.gennorm |
| scifort_fit_bridge | fit_gennorm_censored |  |  | scifort_gennorm_fit_censored_f64 |  | fit_bridge.gennorm_censored |
| scifort_fit_bridge | fit_genpareto |  |  | scifort_genpareto_fit_f64 |  | fit_bridge.genpareto |
| scifort_fit_bridge | fit_genpareto_censored |  |  | scifort_genpareto_fit_censored_f64 |  | fit_bridge.genpareto_censored |
| scifort_fit_bridge | fit_geometric |  |  | scifort_geometric_fit_f64 |  | fit_bridge.geometric |
| scifort_fit_bridge | fit_geometric_int |  |  | scifort_geometric_fit_int_f64 |  | fit_bridge.geometric_int |
| scifort_fit_bridge | fit_gibrat |  |  | scifort_gibrat_fit_f64 |  | fit_bridge.gibrat |
| scifort_fit_bridge | fit_gibrat_censored |  |  | scifort_gibrat_fit_censored_f64 |  | fit_bridge.gibrat_censored |
| scifort_fit_bridge | fit_gompertz |  |  | scifort_gompertz_fit_f64 |  | fit_bridge.gompertz |
| scifort_fit_bridge | fit_gompertz_censored |  |  | scifort_gompertz_fit_censored_f64 |  | fit_bridge.gompertz_censored |
| scifort_fit_bridge | fit_gumbel_l |  |  | scifort_gumbel_l_fit_f64 |  | fit_bridge.gumbel_l |
| scifort_fit_bridge | fit_gumbel_l_censored |  |  | scifort_gumbel_l_fit_censored_f64 |  | fit_bridge.gumbel_l_censored |
| scifort_fit_bridge | fit_gumbel_r |  |  | scifort_gumbel_r_fit_f64 |  | fit_bridge.gumbel_r |
| scifort_fit_bridge | fit_gumbel_r_censored |  |  | scifort_gumbel_r_fit_censored_f64 |  | fit_bridge.gumbel_r_censored |
| scifort_fit_bridge | fit_halfcauchy |  |  | scifort_halfcauchy_fit_f64 |  | fit_bridge.halfcauchy |
| scifort_fit_bridge | fit_halfcauchy_censored |  |  | scifort_halfcauchy_fit_censored_f64 |  | fit_bridge.halfcauchy_censored |
| scifort_fit_bridge | fit_halfgennorm |  |  | scifort_halfgennorm_fit_f64 |  | fit_bridge.halfgennorm |
| scifort_fit_bridge | fit_halfgennorm_censored |  |  | scifort_halfgennorm_fit_censored_f64 |  | fit_bridge.halfgennorm_censored |
| scifort_fit_bridge | fit_halflogistic |  |  | scifort_halflogistic_fit_f64 |  | fit_bridge.halflogistic |
| scifort_fit_bridge | fit_halflogistic_censored |  |  | scifort_halflogistic_fit_censored_f64 |  | fit_bridge.halflogistic_censored |
| scifort_fit_bridge | fit_halfnorm |  |  | scifort_halfnorm_fit_f64 |  | fit_bridge.halfnorm |
| scifort_fit_bridge | fit_halfnorm_censored |  |  | scifort_halfnorm_fit_censored_f64 |  | fit_bridge.halfnorm_censored |
| scifort_fit_bridge | fit_hypergeom |  |  | scifort_hypergeom_fit_f64 |  | fit_bridge.hypergeom |
| scifort_fit_bridge | fit_hypergeom_int |  |  | scifort_hypergeom_fit_int_f64 |  | fit_bridge.hypergeom_int |
| scifort_fit_bridge | fit_hypsecant |  |  | scifort_hypsecant_fit_f64 |  | fit_bridge.hypsecant |
| scifort_fit_bridge | fit_hypsecant_censored |  |  | scifort_hypsecant_fit_censored_f64 |  | fit_bridge.hypsecant_censored |
| scifort_fit_bridge | fit_invgamma |  |  | scifort_invgamma_fit_f64 |  | fit_bridge.invgamma |
| scifort_fit_bridge | fit_invgamma_censored |  |  | scifort_invgamma_fit_censored_f64 |  | fit_bridge.invgamma_censored |
| scifort_fit_bridge | fit_invgauss |  |  | scifort_invgauss_fit_f64 |  | fit_bridge.invgauss |
| scifort_fit_bridge | fit_invgauss_censored |  |  | scifort_invgauss_fit_censored_f64 |  | fit_bridge.invgauss_censored |
| scifort_fit_bridge | fit_invweibull |  |  | scifort_invweibull_fit_f64 |  | fit_bridge.invweibull |
| scifort_fit_bridge | fit_invweibull_censored |  |  | scifort_invweibull_fit_censored_f64 |  | fit_bridge.invweibull_censored |
| scifort_fit_bridge | fit_irwinhall |  |  | scifort_irwinhall_fit_f64 |  | fit_bridge.irwinhall |
| scifort_fit_bridge | fit_irwinhall_censored |  |  | scifort_irwinhall_fit_censored_f64 |  | fit_bridge.irwinhall_censored |
| scifort_fit_bridge | fit_jf_skew_t |  |  | scifort_jf_skew_t_fit_f64 |  | fit_bridge.jf_skew_t |
| scifort_fit_bridge | fit_jf_skew_t_censored |  |  | scifort_jf_skew_t_fit_censored_f64 |  | fit_bridge.jf_skew_t_censored |
| scifort_fit_bridge | fit_johnsonsb |  |  | scifort_johnsonsb_fit_f64 |  | fit_bridge.johnsonsb |
| scifort_fit_bridge | fit_johnsonsb_censored |  |  | scifort_johnsonsb_fit_censored_f64 |  | fit_bridge.johnsonsb_censored |
| scifort_fit_bridge | fit_johnsonsu |  |  | scifort_johnsonsu_fit_f64 |  | fit_bridge.johnsonsu |
| scifort_fit_bridge | fit_johnsonsu_censored |  |  | scifort_johnsonsu_fit_censored_f64 |  | fit_bridge.johnsonsu_censored |
| scifort_fit_bridge | fit_kappa3 |  |  | scifort_kappa3_fit_f64 |  | fit_bridge.kappa3 |
| scifort_fit_bridge | fit_kappa3_censored |  |  | scifort_kappa3_fit_censored_f64 |  | fit_bridge.kappa3_censored |
| scifort_fit_bridge | fit_kappa4 |  |  | scifort_kappa4_fit_f64 |  | fit_bridge.kappa4 |
| scifort_fit_bridge | fit_kappa4_censored |  |  | scifort_kappa4_fit_censored_f64 |  | fit_bridge.kappa4_censored |
| scifort_fit_bridge | fit_ksone |  |  | scifort_ksone_fit_f64 |  | fit_bridge.ksone |
| scifort_fit_bridge | fit_ksone_censored |  |  | scifort_ksone_fit_censored_f64 |  | fit_bridge.ksone_censored |
| scifort_fit_bridge | fit_kstwo |  |  | scifort_kstwo_fit_f64 |  | fit_bridge.kstwo |
| scifort_fit_bridge | fit_kstwo_censored |  |  | scifort_kstwo_fit_censored_f64 |  | fit_bridge.kstwo_censored |
| scifort_fit_bridge | fit_kstwobign |  |  | scifort_kstwobign_fit_f64 |  | fit_bridge.kstwobign |
| scifort_fit_bridge | fit_kstwobign_censored |  |  | scifort_kstwobign_fit_censored_f64 |  | fit_bridge.kstwobign_censored |
| scifort_fit_bridge | fit_landau |  |  | scifort_landau_fit_f64 |  | fit_bridge.landau |
| scifort_fit_bridge | fit_landau_censored |  |  | scifort_landau_fit_censored_f64 |  | fit_bridge.landau_censored |
| scifort_fit_bridge | fit_laplace |  |  | scifort_laplace_fit_f64 |  | fit_bridge.laplace |
| scifort_fit_bridge | fit_laplace_asymmetric |  |  | scifort_laplace_asymmetric_fit_f64 |  | fit_bridge.laplace_asymmetric |
| scifort_fit_bridge | fit_laplace_asymmetric_censored |  |  | scifort_laplace_asymmetric_fit_censored_f64 |  | fit_bridge.laplace_asymmetric_censored |
| scifort_fit_bridge | fit_laplace_censored |  |  | scifort_laplace_fit_censored_f64 |  | fit_bridge.laplace_censored |
| scifort_fit_bridge | fit_levy |  |  | scifort_levy_fit_f64 |  | fit_bridge.levy |
| scifort_fit_bridge | fit_levy_censored |  |  | scifort_levy_fit_censored_f64 |  | fit_bridge.levy_censored |
| scifort_fit_bridge | fit_levy_l |  |  | scifort_levy_l_fit_f64 |  | fit_bridge.levy_l |
| scifort_fit_bridge | fit_levy_l_censored |  |  | scifort_levy_l_fit_censored_f64 |  | fit_bridge.levy_l_censored |
| scifort_fit_bridge | fit_levy_stable |  |  | scifort_levy_stable_fit_f64 |  | fit_bridge.levy_stable |
| scifort_fit_bridge | fit_levy_stable_censored |  |  | scifort_levy_stable_fit_censored_f64 |  | fit_bridge.levy_stable_censored |
| scifort_fit_bridge | fit_loggamma |  |  | scifort_loggamma_fit_f64 |  | fit_bridge.loggamma |
| scifort_fit_bridge | fit_loggamma_censored |  |  | scifort_loggamma_fit_censored_f64 |  | fit_bridge.loggamma_censored |
| scifort_fit_bridge | fit_logistic |  |  | scifort_logistic_fit_f64 |  | fit_bridge.logistic |
| scifort_fit_bridge | fit_logistic_censored |  |  | scifort_logistic_fit_censored_f64 |  | fit_bridge.logistic_censored |
| scifort_fit_bridge | fit_loglaplace |  |  | scifort_loglaplace_fit_f64 |  | fit_bridge.loglaplace |
| scifort_fit_bridge | fit_loglaplace_censored |  |  | scifort_loglaplace_fit_censored_f64 |  | fit_bridge.loglaplace_censored |
| scifort_fit_bridge | fit_lognormal |  |  | scifort_lognormal_fit_f64 |  | fit_bridge.lognormal |
| scifort_fit_bridge | fit_lognormal_censored |  |  | scifort_lognormal_fit_censored_f64 |  | fit_bridge.lognormal_censored |
| scifort_fit_bridge | fit_logser |  |  | scifort_logser_fit_f64 |  | fit_bridge.logser |
| scifort_fit_bridge | fit_logser_int |  |  | scifort_logser_fit_int_f64 |  | fit_bridge.logser_int |
| scifort_fit_bridge | fit_loguniform |  |  | scifort_loguniform_fit_f64 |  | fit_bridge.loguniform |
| scifort_fit_bridge | fit_loguniform_censored |  |  | scifort_loguniform_fit_censored_f64 |  | fit_bridge.loguniform_censored |
| scifort_fit_bridge | fit_lomax |  |  | scifort_lomax_fit_f64 |  | fit_bridge.lomax |
| scifort_fit_bridge | fit_lomax_censored |  |  | scifort_lomax_fit_censored_f64 |  | fit_bridge.lomax_censored |
| scifort_fit_bridge | fit_maxwell |  |  | scifort_maxwell_fit_f64 |  | fit_bridge.maxwell |
| scifort_fit_bridge | fit_maxwell_censored |  |  | scifort_maxwell_fit_censored_f64 |  | fit_bridge.maxwell_censored |
| scifort_fit_bridge | fit_mielke |  |  | scifort_mielke_fit_f64 |  | fit_bridge.mielke |
| scifort_fit_bridge | fit_mielke_censored |  |  | scifort_mielke_fit_censored_f64 |  | fit_bridge.mielke_censored |
| scifort_fit_bridge | fit_moyal |  |  | scifort_moyal_fit_f64 |  | fit_bridge.moyal |
| scifort_fit_bridge | fit_moyal_censored |  |  | scifort_moyal_fit_censored_f64 |  | fit_bridge.moyal_censored |
| scifort_fit_bridge | fit_nakagami |  |  | scifort_nakagami_fit_f64 |  | fit_bridge.nakagami |
| scifort_fit_bridge | fit_nakagami_censored |  |  | scifort_nakagami_fit_censored_f64 |  | fit_bridge.nakagami_censored |
| scifort_fit_bridge | fit_ncf |  |  | scifort_ncf_fit_f64 |  | fit_bridge.ncf |
| scifort_fit_bridge | fit_ncf_censored |  |  | scifort_ncf_fit_censored_f64 |  | fit_bridge.ncf_censored |
| scifort_fit_bridge | fit_nchypergeom_fisher |  |  | scifort_nchypergeom_fisher_fit_f64 |  | fit_bridge.nchypergeom_fisher |
| scifort_fit_bridge | fit_nchypergeom_fisher_int |  |  | scifort_nchypergeom_fisher_fit_int_f64 |  | fit_bridge.nchypergeom_fisher_int |
| scifort_fit_bridge | fit_nchypergeom_wallenius |  |  | scifort_nchypergeom_wallenius_fit_f64 |  | fit_bridge.nchypergeom_wallenius |
| scifort_fit_bridge | fit_nchypergeom_wallenius_int |  |  | scifort_nchypergeom_wallenius_fit_int_f64 |  | fit_bridge.nchypergeom_wallenius_int |
| scifort_fit_bridge | fit_nct |  |  | scifort_nct_fit_f64 |  | fit_bridge.nct |
| scifort_fit_bridge | fit_nct_censored |  |  | scifort_nct_fit_censored_f64 |  | fit_bridge.nct_censored |
| scifort_fit_bridge | fit_ncx2 |  |  | scifort_ncx2_fit_f64 |  | fit_bridge.ncx2 |
| scifort_fit_bridge | fit_ncx2_censored |  |  | scifort_ncx2_fit_censored_f64 |  | fit_bridge.ncx2_censored |
| scifort_fit_bridge | fit_negative_binomial |  |  | scifort_negative_binomial_fit_f64 |  | fit_bridge.negative_binomial |
| scifort_fit_bridge | fit_negative_binomial_int |  |  | scifort_negative_binomial_fit_int_f64 |  | fit_bridge.negative_binomial_int |
| scifort_fit_bridge | fit_nhypergeom |  |  | scifort_nhypergeom_fit_f64 |  | fit_bridge.nhypergeom |
| scifort_fit_bridge | fit_nhypergeom_int |  |  | scifort_nhypergeom_fit_int_f64 |  | fit_bridge.nhypergeom_int |
| scifort_fit_bridge | fit_normal |  |  | scifort_normal_fit_f64 |  | fit_bridge.normal |
| scifort_fit_bridge | fit_normal_censored |  |  | scifort_normal_fit_censored_f64 |  | fit_bridge.normal_censored |
| scifort_fit_bridge | fit_norminvgauss |  |  | scifort_norminvgauss_fit_f64 |  | fit_bridge.norminvgauss |
| scifort_fit_bridge | fit_norminvgauss_censored |  |  | scifort_norminvgauss_fit_censored_f64 |  | fit_bridge.norminvgauss_censored |
| scifort_fit_bridge | fit_pareto |  |  | scifort_pareto_fit_f64 |  | fit_bridge.pareto |
| scifort_fit_bridge | fit_pareto_censored |  |  | scifort_pareto_fit_censored_f64 |  | fit_bridge.pareto_censored |
| scifort_fit_bridge | fit_pearson3 |  |  | scifort_pearson3_fit_f64 |  | fit_bridge.pearson3 |
| scifort_fit_bridge | fit_pearson3_censored |  |  | scifort_pearson3_fit_censored_f64 |  | fit_bridge.pearson3_censored |
| scifort_fit_bridge | fit_planck |  |  | scifort_planck_fit_f64 |  | fit_bridge.planck |
| scifort_fit_bridge | fit_planck_int |  |  | scifort_planck_fit_int_f64 |  | fit_bridge.planck_int |
| scifort_fit_bridge | fit_poisson |  |  | scifort_poisson_fit_f64 |  | fit_bridge.poisson |
| scifort_fit_bridge | fit_poisson_binom |  |  | scifort_poisson_binom_fit_f64 |  | fit_bridge.poisson_binom |
| scifort_fit_bridge | fit_poisson_binom_int |  |  | scifort_poisson_binom_fit_int_f64 |  | fit_bridge.poisson_binom_int |
| scifort_fit_bridge | fit_poisson_int |  |  | scifort_poisson_fit_int_f64 |  | fit_bridge.poisson_int |
| scifort_fit_bridge | fit_powerlaw |  |  | scifort_powerlaw_fit_f64 |  | fit_bridge.powerlaw |
| scifort_fit_bridge | fit_powerlaw_censored |  |  | scifort_powerlaw_fit_censored_f64 |  | fit_bridge.powerlaw_censored |
| scifort_fit_bridge | fit_powerlognorm |  |  | scifort_powerlognorm_fit_f64 |  | fit_bridge.powerlognorm |
| scifort_fit_bridge | fit_powerlognorm_censored |  |  | scifort_powerlognorm_fit_censored_f64 |  | fit_bridge.powerlognorm_censored |
| scifort_fit_bridge | fit_powernorm |  |  | scifort_powernorm_fit_f64 |  | fit_bridge.powernorm |
| scifort_fit_bridge | fit_powernorm_censored |  |  | scifort_powernorm_fit_censored_f64 |  | fit_bridge.powernorm_censored |
| scifort_fit_bridge | fit_randint |  |  | scifort_randint_fit_f64 |  | fit_bridge.randint |
| scifort_fit_bridge | fit_randint_int |  |  | scifort_randint_fit_int_f64 |  | fit_bridge.randint_int |
| scifort_fit_bridge | fit_rayleigh |  |  | scifort_rayleigh_fit_f64 |  | fit_bridge.rayleigh |
| scifort_fit_bridge | fit_rayleigh_censored |  |  | scifort_rayleigh_fit_censored_f64 |  | fit_bridge.rayleigh_censored |
| scifort_fit_bridge | fit_rdist |  |  | scifort_rdist_fit_f64 |  | fit_bridge.rdist |
| scifort_fit_bridge | fit_rdist_censored |  |  | scifort_rdist_fit_censored_f64 |  | fit_bridge.rdist_censored |
| scifort_fit_bridge | fit_recipinvgauss |  |  | scifort_recipinvgauss_fit_f64 |  | fit_bridge.recipinvgauss |
| scifort_fit_bridge | fit_recipinvgauss_censored |  |  | scifort_recipinvgauss_fit_censored_f64 |  | fit_bridge.recipinvgauss_censored |
| scifort_fit_bridge | fit_rel_breitwigner |  |  | scifort_rel_breitwigner_fit_f64 |  | fit_bridge.rel_breitwigner |
| scifort_fit_bridge | fit_rel_breitwigner_censored |  |  | scifort_rel_breitwigner_fit_censored_f64 |  | fit_bridge.rel_breitwigner_censored |
| scifort_fit_bridge | fit_rice |  |  | scifort_rice_fit_f64 |  | fit_bridge.rice |
| scifort_fit_bridge | fit_rice_censored |  |  | scifort_rice_fit_censored_f64 |  | fit_bridge.rice_censored |
| scifort_fit_bridge | fit_semicircular |  |  | scifort_semicircular_fit_f64 |  | fit_bridge.semicircular |
| scifort_fit_bridge | fit_semicircular_censored |  |  | scifort_semicircular_fit_censored_f64 |  | fit_bridge.semicircular_censored |
| scifort_fit_bridge | fit_skellam |  |  | scifort_skellam_fit_f64 |  | fit_bridge.skellam |
| scifort_fit_bridge | fit_skellam_int |  |  | scifort_skellam_fit_int_f64 |  | fit_bridge.skellam_int |
| scifort_fit_bridge | fit_skewcauchy |  |  | scifort_skewcauchy_fit_f64 |  | fit_bridge.skewcauchy |
| scifort_fit_bridge | fit_skewcauchy_censored |  |  | scifort_skewcauchy_fit_censored_f64 |  | fit_bridge.skewcauchy_censored |
| scifort_fit_bridge | fit_skewnorm |  |  | scifort_skewnorm_fit_f64 |  | fit_bridge.skewnorm |
| scifort_fit_bridge | fit_skewnorm_censored |  |  | scifort_skewnorm_fit_censored_f64 |  | fit_bridge.skewnorm_censored |
| scifort_fit_bridge | fit_studentized_range |  |  | scifort_studentized_range_fit_f64 |  | fit_bridge.studentized_range |
| scifort_fit_bridge | fit_studentized_range_censored |  |  | scifort_studentized_range_fit_censored_f64 |  | fit_bridge.studentized_range_censored |
| scifort_fit_bridge | fit_t |  |  | scifort_t_fit_f64 |  | fit_bridge.t |
| scifort_fit_bridge | fit_t_censored |  |  | scifort_t_fit_censored_f64 |  | fit_bridge.t_censored |
| scifort_fit_bridge | fit_trapezoid |  |  | scifort_trapezoid_fit_f64 |  | fit_bridge.trapezoid |
| scifort_fit_bridge | fit_trapezoid_censored |  |  | scifort_trapezoid_fit_censored_f64 |  | fit_bridge.trapezoid_censored |
| scifort_fit_bridge | fit_triang |  |  | scifort_triang_fit_f64 |  | fit_bridge.triang |
| scifort_fit_bridge | fit_triang_censored |  |  | scifort_triang_fit_censored_f64 |  | fit_bridge.triang_censored |
| scifort_fit_bridge | fit_truncexpon |  |  | scifort_truncexpon_fit_f64 |  | fit_bridge.truncexpon |
| scifort_fit_bridge | fit_truncexpon_censored |  |  | scifort_truncexpon_fit_censored_f64 |  | fit_bridge.truncexpon_censored |
| scifort_fit_bridge | fit_truncnorm |  |  | scifort_truncnorm_fit_f64 |  | fit_bridge.truncnorm |
| scifort_fit_bridge | fit_truncnorm_censored |  |  | scifort_truncnorm_fit_censored_f64 |  | fit_bridge.truncnorm_censored |
| scifort_fit_bridge | fit_truncpareto |  |  | scifort_truncpareto_fit_f64 |  | fit_bridge.truncpareto |
| scifort_fit_bridge | fit_truncpareto_censored |  |  | scifort_truncpareto_fit_censored_f64 |  | fit_bridge.truncpareto_censored |
| scifort_fit_bridge | fit_truncweibull_min |  |  | scifort_truncweibull_min_fit_f64 |  | fit_bridge.truncweibull_min |
| scifort_fit_bridge | fit_truncweibull_min_censored |  |  | scifort_truncweibull_min_fit_censored_f64 |  | fit_bridge.truncweibull_min_censored |
| scifort_fit_bridge | fit_tukeylambda |  |  | scifort_tukeylambda_fit_f64 |  | fit_bridge.tukeylambda |
| scifort_fit_bridge | fit_tukeylambda_censored |  |  | scifort_tukeylambda_fit_censored_f64 |  | fit_bridge.tukeylambda_censored |
| scifort_fit_bridge | fit_uniform |  |  | scifort_uniform_fit_f64 |  | fit_bridge.uniform |
| scifort_fit_bridge | fit_uniform_censored |  |  | scifort_uniform_fit_censored_f64 |  | fit_bridge.uniform_censored |
| scifort_fit_bridge | fit_vonmises |  |  | scifort_vonmises_fit_f64 |  | fit_bridge.vonmises |
| scifort_fit_bridge | fit_vonmises_censored |  |  | scifort_vonmises_fit_censored_f64 |  | fit_bridge.vonmises_censored |
| scifort_fit_bridge | fit_vonmises_line |  |  | scifort_vonmises_line_fit_f64 |  | fit_bridge.vonmises_line |
| scifort_fit_bridge | fit_vonmises_line_censored |  |  | scifort_vonmises_line_fit_censored_f64 |  | fit_bridge.vonmises_line_censored |
| scifort_fit_bridge | fit_wald |  |  | scifort_wald_fit_f64 |  | fit_bridge.wald |
| scifort_fit_bridge | fit_wald_censored |  |  | scifort_wald_fit_censored_f64 |  | fit_bridge.wald_censored |
| scifort_fit_bridge | fit_weibull |  |  | scifort_weibull_fit_f64 |  | fit_bridge.weibull |
| scifort_fit_bridge | fit_weibull_censored |  |  | scifort_weibull_fit_censored_f64 |  | fit_bridge.weibull_censored |
| scifort_fit_bridge | fit_weibull_max |  |  | scifort_weibull_max_fit_f64 |  | fit_bridge.weibull_max |
| scifort_fit_bridge | fit_weibull_max_censored |  |  | scifort_weibull_max_fit_censored_f64 |  | fit_bridge.weibull_max_censored |
| scifort_fit_bridge | fit_wrapcauchy |  |  | scifort_wrapcauchy_fit_f64 |  | fit_bridge.wrapcauchy |
| scifort_fit_bridge | fit_wrapcauchy_censored |  |  | scifort_wrapcauchy_fit_censored_f64 |  | fit_bridge.wrapcauchy_censored |
| scifort_fit_bridge | fit_yulesimon |  |  | scifort_yulesimon_fit_f64 |  | fit_bridge.yulesimon |
| scifort_fit_bridge | fit_yulesimon_int |  |  | scifort_yulesimon_fit_int_f64 |  | fit_bridge.yulesimon_int |
| scifort_fit_bridge | fit_zipf |  |  | scifort_zipf_fit_f64 |  | fit_bridge.zipf |
| scifort_fit_bridge | fit_zipf_int |  |  | scifort_zipf_fit_int_f64 |  | fit_bridge.zipf_int |
| scifort_fit_bridge | fit_zipfian |  |  | scifort_zipfian_fit_f64 |  | fit_bridge.zipfian |
| scifort_fit_bridge | fit_zipfian_int |  |  | scifort_zipfian_fit_int_f64 |  | fit_bridge.zipfian_int |
| scifort_foldcauchy_probability_bridge | foldcauchy_cdf | scifort_foldcauchy_cdf_f64 | scifort_foldcauchy_cdf_vec_f64 |  | scifort_foldcauchy_cdf_elementwise_f64 | foldcauchy.cdf |
| scifort_foldcauchy_probability_bridge | foldcauchy_isf | scifort_foldcauchy_isf_f64 | scifort_foldcauchy_isf_vec_f64 |  | scifort_foldcauchy_isf_elementwise_f64 | foldcauchy.isf |
| scifort_foldcauchy_probability_bridge | foldcauchy_logcdf | scifort_foldcauchy_logcdf_f64 | scifort_foldcauchy_logcdf_vec_f64 |  | scifort_foldcauchy_logcdf_elementwise_f64 | foldcauchy.logcdf |
| scifort_foldcauchy_probability_bridge | foldcauchy_logpdf | scifort_foldcauchy_logpdf_f64 | scifort_foldcauchy_logpdf_vec_f64 |  | scifort_foldcauchy_logpdf_elementwise_f64 | foldcauchy.logpdf |
| scifort_foldcauchy_probability_bridge | foldcauchy_logsf | scifort_foldcauchy_logsf_f64 | scifort_foldcauchy_logsf_vec_f64 |  | scifort_foldcauchy_logsf_elementwise_f64 | foldcauchy.logsf |
| scifort_foldcauchy_probability_bridge | foldcauchy_pdf | scifort_foldcauchy_pdf_f64 | scifort_foldcauchy_pdf_vec_f64 |  | scifort_foldcauchy_pdf_elementwise_f64 | foldcauchy.pdf |
| scifort_foldcauchy_probability_bridge | foldcauchy_ppf | scifort_foldcauchy_ppf_f64 | scifort_foldcauchy_ppf_vec_f64 |  | scifort_foldcauchy_ppf_elementwise_f64 | foldcauchy.ppf |
| scifort_foldcauchy_probability_bridge | foldcauchy_sf | scifort_foldcauchy_sf_f64 | scifort_foldcauchy_sf_vec_f64 |  | scifort_foldcauchy_sf_elementwise_f64 | foldcauchy.sf |
| scifort_foldnorm_probability_bridge | foldnorm_cdf | scifort_foldnorm_cdf_f64 | scifort_foldnorm_cdf_vec_f64 |  | scifort_foldnorm_cdf_elementwise_f64 | foldnorm.cdf |
| scifort_foldnorm_probability_bridge | foldnorm_isf | scifort_foldnorm_isf_f64 | scifort_foldnorm_isf_vec_f64 |  | scifort_foldnorm_isf_elementwise_f64 | foldnorm.isf |
| scifort_foldnorm_probability_bridge | foldnorm_logcdf | scifort_foldnorm_logcdf_f64 | scifort_foldnorm_logcdf_vec_f64 |  | scifort_foldnorm_logcdf_elementwise_f64 | foldnorm.logcdf |
| scifort_foldnorm_probability_bridge | foldnorm_logpdf | scifort_foldnorm_logpdf_f64 | scifort_foldnorm_logpdf_vec_f64 |  | scifort_foldnorm_logpdf_elementwise_f64 | foldnorm.logpdf |
| scifort_foldnorm_probability_bridge | foldnorm_logsf | scifort_foldnorm_logsf_f64 | scifort_foldnorm_logsf_vec_f64 |  | scifort_foldnorm_logsf_elementwise_f64 | foldnorm.logsf |
| scifort_foldnorm_probability_bridge | foldnorm_pdf | scifort_foldnorm_pdf_f64 | scifort_foldnorm_pdf_vec_f64 |  | scifort_foldnorm_pdf_elementwise_f64 | foldnorm.pdf |
| scifort_foldnorm_probability_bridge | foldnorm_ppf | scifort_foldnorm_ppf_f64 | scifort_foldnorm_ppf_vec_f64 |  | scifort_foldnorm_ppf_elementwise_f64 | foldnorm.ppf |
| scifort_foldnorm_probability_bridge | foldnorm_sf | scifort_foldnorm_sf_f64 | scifort_foldnorm_sf_vec_f64 |  | scifort_foldnorm_sf_elementwise_f64 | foldnorm.sf |
| scifort_gamma | gamma_cdf | scifort_gamma_cdf_f64 | scifort_gamma_cdf_vec_f64 |  | scifort_gamma_cdf_elementwise_f64 | gamma.cdf |
| scifort_gamma | gamma_isf | scifort_gamma_isf_f64 | scifort_gamma_isf_vec_f64 |  | scifort_gamma_isf_elementwise_f64 | gamma.isf |
| scifort_gamma | gamma_logcdf | scifort_gamma_logcdf_f64 | scifort_gamma_logcdf_vec_f64 |  | scifort_gamma_logcdf_elementwise_f64 | gamma.logcdf |
| scifort_gamma | gamma_logpdf | scifort_gamma_logpdf_f64 | scifort_gamma_logpdf_vec_f64 |  | scifort_gamma_logpdf_elementwise_f64 | gamma.logpdf |
| scifort_gamma | gamma_logsf | scifort_gamma_logsf_f64 | scifort_gamma_logsf_vec_f64 |  | scifort_gamma_logsf_elementwise_f64 | gamma.logsf |
| scifort_gamma | gamma_pdf | scifort_gamma_pdf_f64 | scifort_gamma_pdf_vec_f64 |  | scifort_gamma_pdf_elementwise_f64 | gamma.pdf |
| scifort_gamma | gamma_ppf | scifort_gamma_ppf_f64 | scifort_gamma_ppf_vec_f64 |  | scifort_gamma_ppf_elementwise_f64 | gamma.ppf |
| scifort_gamma | gamma_sf | scifort_gamma_sf_f64 | scifort_gamma_sf_vec_f64 |  | scifort_gamma_sf_elementwise_f64 | gamma.sf |
| scifort_gausshyper_probability_bridge | gausshyper_cdf | scifort_gausshyper_cdf_f64 | scifort_gausshyper_cdf_vec_f64 |  | scifort_gausshyper_cdf_elementwise_f64 | gausshyper.cdf |
| scifort_gausshyper_probability_bridge | gausshyper_isf | scifort_gausshyper_isf_f64 | scifort_gausshyper_isf_vec_f64 |  | scifort_gausshyper_isf_elementwise_f64 | gausshyper.isf |
| scifort_gausshyper_probability_bridge | gausshyper_logcdf | scifort_gausshyper_logcdf_f64 | scifort_gausshyper_logcdf_vec_f64 |  | scifort_gausshyper_logcdf_elementwise_f64 | gausshyper.logcdf |
| scifort_gausshyper_probability_bridge | gausshyper_logpdf | scifort_gausshyper_logpdf_f64 | scifort_gausshyper_logpdf_vec_f64 |  | scifort_gausshyper_logpdf_elementwise_f64 | gausshyper.logpdf |
| scifort_gausshyper_probability_bridge | gausshyper_logsf | scifort_gausshyper_logsf_f64 | scifort_gausshyper_logsf_vec_f64 |  | scifort_gausshyper_logsf_elementwise_f64 | gausshyper.logsf |
| scifort_gausshyper_probability_bridge | gausshyper_pdf | scifort_gausshyper_pdf_f64 | scifort_gausshyper_pdf_vec_f64 |  | scifort_gausshyper_pdf_elementwise_f64 | gausshyper.pdf |
| scifort_gausshyper_probability_bridge | gausshyper_ppf | scifort_gausshyper_ppf_f64 | scifort_gausshyper_ppf_vec_f64 |  | scifort_gausshyper_ppf_elementwise_f64 | gausshyper.ppf |
| scifort_gausshyper_probability_bridge | gausshyper_sf | scifort_gausshyper_sf_f64 | scifort_gausshyper_sf_vec_f64 |  | scifort_gausshyper_sf_elementwise_f64 | gausshyper.sf |
| scifort_gaussian_kde_bridge | kde_covariance |  |  | scifort_gaussian_kde_covariance_f64 |  | kde_bridge.covariance |
| scifort_gaussian_kde_bridge | kde_create |  |  | scifort_gaussian_kde_create_f64 |  | kde_bridge.create |
| scifort_gaussian_kde_bridge | kde_destroy |  |  | scifort_gaussian_kde_destroy_f64 |  | kde_bridge.destroy |
| scifort_gaussian_kde_bridge | kde_info |  |  | scifort_gaussian_kde_info_f64 |  | kde_bridge.info |
| scifort_gaussian_kde_bridge | kde_integrate_box |  |  | scifort_gaussian_kde_integrate_box_f64 |  | kde_bridge.integrate_box |
| scifort_gaussian_kde_bridge | kde_integrate_box_1d |  |  | scifort_gaussian_kde_integrate_box_1d_f64 |  | kde_bridge.integrate_box_1d |
| scifort_gaussian_kde_bridge | kde_integrate_gaussian |  |  | scifort_gaussian_kde_integrate_gaussian_f64 |  | kde_bridge.integrate_gaussian |
| scifort_gaussian_kde_bridge | kde_integrate_kde |  |  | scifort_gaussian_kde_integrate_kde_f64 |  | kde_bridge.integrate_kde |
| scifort_gaussian_kde_bridge | kde_inv_cov |  |  | scifort_gaussian_kde_inv_cov_f64 |  | kde_bridge.inv_cov |
| scifort_gaussian_kde_bridge | kde_logpdf |  |  | scifort_gaussian_kde_logpdf_f64 |  | kde_bridge.logpdf |
| scifort_gaussian_kde_bridge | kde_marginal |  |  | scifort_gaussian_kde_marginal_f64 |  | kde_bridge.marginal |
| scifort_gaussian_kde_bridge | kde_pdf |  |  | scifort_gaussian_kde_pdf_f64 |  | kde_bridge.pdf |
| scifort_gaussian_kde_bridge | kde_resample |  |  | scifort_gaussian_kde_resample_f64 |  | kde_bridge.resample |
| scifort_gaussian_kde_bridge | kde_set_bandwidth |  |  | scifort_gaussian_kde_set_bandwidth_f64 |  | kde_bridge.set_bandwidth |
| scifort_genexpon_probability_bridge | genexpon_cdf | scifort_genexpon_cdf_f64 | scifort_genexpon_cdf_vec_f64 |  | scifort_genexpon_cdf_elementwise_f64 | genexpon.cdf |
| scifort_genexpon_probability_bridge | genexpon_isf | scifort_genexpon_isf_f64 | scifort_genexpon_isf_vec_f64 |  | scifort_genexpon_isf_elementwise_f64 | genexpon.isf |
| scifort_genexpon_probability_bridge | genexpon_logcdf | scifort_genexpon_logcdf_f64 | scifort_genexpon_logcdf_vec_f64 |  | scifort_genexpon_logcdf_elementwise_f64 | genexpon.logcdf |
| scifort_genexpon_probability_bridge | genexpon_logpdf | scifort_genexpon_logpdf_f64 | scifort_genexpon_logpdf_vec_f64 |  | scifort_genexpon_logpdf_elementwise_f64 | genexpon.logpdf |
| scifort_genexpon_probability_bridge | genexpon_logsf | scifort_genexpon_logsf_f64 | scifort_genexpon_logsf_vec_f64 |  | scifort_genexpon_logsf_elementwise_f64 | genexpon.logsf |
| scifort_genexpon_probability_bridge | genexpon_pdf | scifort_genexpon_pdf_f64 | scifort_genexpon_pdf_vec_f64 |  | scifort_genexpon_pdf_elementwise_f64 | genexpon.pdf |
| scifort_genexpon_probability_bridge | genexpon_ppf | scifort_genexpon_ppf_f64 | scifort_genexpon_ppf_vec_f64 |  | scifort_genexpon_ppf_elementwise_f64 | genexpon.ppf |
| scifort_genexpon_probability_bridge | genexpon_sf | scifort_genexpon_sf_f64 | scifort_genexpon_sf_vec_f64 |  | scifort_genexpon_sf_elementwise_f64 | genexpon.sf |
| scifort_genextreme_probability_bridge | genextreme_cdf | scifort_genextreme_cdf_f64 | scifort_genextreme_cdf_vec_f64 |  | scifort_genextreme_cdf_elementwise_f64 | genextreme.cdf |
| scifort_genextreme_probability_bridge | genextreme_isf | scifort_genextreme_isf_f64 | scifort_genextreme_isf_vec_f64 |  | scifort_genextreme_isf_elementwise_f64 | genextreme.isf |
| scifort_genextreme_probability_bridge | genextreme_logcdf | scifort_genextreme_logcdf_f64 | scifort_genextreme_logcdf_vec_f64 |  | scifort_genextreme_logcdf_elementwise_f64 | genextreme.logcdf |
| scifort_genextreme_probability_bridge | genextreme_logpdf | scifort_genextreme_logpdf_f64 | scifort_genextreme_logpdf_vec_f64 |  | scifort_genextreme_logpdf_elementwise_f64 | genextreme.logpdf |
| scifort_genextreme_probability_bridge | genextreme_logsf | scifort_genextreme_logsf_f64 | scifort_genextreme_logsf_vec_f64 |  | scifort_genextreme_logsf_elementwise_f64 | genextreme.logsf |
| scifort_genextreme_probability_bridge | genextreme_pdf | scifort_genextreme_pdf_f64 | scifort_genextreme_pdf_vec_f64 |  | scifort_genextreme_pdf_elementwise_f64 | genextreme.pdf |
| scifort_genextreme_probability_bridge | genextreme_ppf | scifort_genextreme_ppf_f64 | scifort_genextreme_ppf_vec_f64 |  | scifort_genextreme_ppf_elementwise_f64 | genextreme.ppf |
| scifort_genextreme_probability_bridge | genextreme_sf | scifort_genextreme_sf_f64 | scifort_genextreme_sf_vec_f64 |  | scifort_genextreme_sf_elementwise_f64 | genextreme.sf |
| scifort_gengamma_probability_bridge | gengamma_cdf | scifort_gengamma_cdf_f64 | scifort_gengamma_cdf_vec_f64 |  | scifort_gengamma_cdf_elementwise_f64 | gengamma.cdf |
| scifort_gengamma_probability_bridge | gengamma_isf | scifort_gengamma_isf_f64 | scifort_gengamma_isf_vec_f64 |  | scifort_gengamma_isf_elementwise_f64 | gengamma.isf |
| scifort_gengamma_probability_bridge | gengamma_logcdf | scifort_gengamma_logcdf_f64 | scifort_gengamma_logcdf_vec_f64 |  | scifort_gengamma_logcdf_elementwise_f64 | gengamma.logcdf |
| scifort_gengamma_probability_bridge | gengamma_logpdf | scifort_gengamma_logpdf_f64 | scifort_gengamma_logpdf_vec_f64 |  | scifort_gengamma_logpdf_elementwise_f64 | gengamma.logpdf |
| scifort_gengamma_probability_bridge | gengamma_logsf | scifort_gengamma_logsf_f64 | scifort_gengamma_logsf_vec_f64 |  | scifort_gengamma_logsf_elementwise_f64 | gengamma.logsf |
| scifort_gengamma_probability_bridge | gengamma_pdf | scifort_gengamma_pdf_f64 | scifort_gengamma_pdf_vec_f64 |  | scifort_gengamma_pdf_elementwise_f64 | gengamma.pdf |
| scifort_gengamma_probability_bridge | gengamma_ppf | scifort_gengamma_ppf_f64 | scifort_gengamma_ppf_vec_f64 |  | scifort_gengamma_ppf_elementwise_f64 | gengamma.ppf |
| scifort_gengamma_probability_bridge | gengamma_sf | scifort_gengamma_sf_f64 | scifort_gengamma_sf_vec_f64 |  | scifort_gengamma_sf_elementwise_f64 | gengamma.sf |
| scifort_genhalflogistic_probability_bridge | genhalflogistic_cdf | scifort_genhalflogistic_cdf_f64 | scifort_genhalflogistic_cdf_vec_f64 |  | scifort_genhalflogistic_cdf_elementwise_f64 | genhalflogistic.cdf |
| scifort_genhalflogistic_probability_bridge | genhalflogistic_isf | scifort_genhalflogistic_isf_f64 | scifort_genhalflogistic_isf_vec_f64 |  | scifort_genhalflogistic_isf_elementwise_f64 | genhalflogistic.isf |
| scifort_genhalflogistic_probability_bridge | genhalflogistic_logcdf | scifort_genhalflogistic_logcdf_f64 | scifort_genhalflogistic_logcdf_vec_f64 |  | scifort_genhalflogistic_logcdf_elementwise_f64 | genhalflogistic.logcdf |
| scifort_genhalflogistic_probability_bridge | genhalflogistic_logpdf | scifort_genhalflogistic_logpdf_f64 | scifort_genhalflogistic_logpdf_vec_f64 |  | scifort_genhalflogistic_logpdf_elementwise_f64 | genhalflogistic.logpdf |
| scifort_genhalflogistic_probability_bridge | genhalflogistic_logsf | scifort_genhalflogistic_logsf_f64 | scifort_genhalflogistic_logsf_vec_f64 |  | scifort_genhalflogistic_logsf_elementwise_f64 | genhalflogistic.logsf |
| scifort_genhalflogistic_probability_bridge | genhalflogistic_pdf | scifort_genhalflogistic_pdf_f64 | scifort_genhalflogistic_pdf_vec_f64 |  | scifort_genhalflogistic_pdf_elementwise_f64 | genhalflogistic.pdf |
| scifort_genhalflogistic_probability_bridge | genhalflogistic_ppf | scifort_genhalflogistic_ppf_f64 | scifort_genhalflogistic_ppf_vec_f64 |  | scifort_genhalflogistic_ppf_elementwise_f64 | genhalflogistic.ppf |
| scifort_genhalflogistic_probability_bridge | genhalflogistic_sf | scifort_genhalflogistic_sf_f64 | scifort_genhalflogistic_sf_vec_f64 |  | scifort_genhalflogistic_sf_elementwise_f64 | genhalflogistic.sf |
| scifort_genhyperbolic_probability_bridge | genhyperbolic_cdf | scifort_genhyperbolic_cdf_f64 | scifort_genhyperbolic_cdf_vec_f64 |  | scifort_genhyperbolic_cdf_elementwise_f64 | genhyperbolic.cdf |
| scifort_genhyperbolic_probability_bridge | genhyperbolic_isf | scifort_genhyperbolic_isf_f64 | scifort_genhyperbolic_isf_vec_f64 |  | scifort_genhyperbolic_isf_elementwise_f64 | genhyperbolic.isf |
| scifort_genhyperbolic_probability_bridge | genhyperbolic_logcdf | scifort_genhyperbolic_logcdf_f64 | scifort_genhyperbolic_logcdf_vec_f64 |  | scifort_genhyperbolic_logcdf_elementwise_f64 | genhyperbolic.logcdf |
| scifort_genhyperbolic_probability_bridge | genhyperbolic_logpdf | scifort_genhyperbolic_logpdf_f64 | scifort_genhyperbolic_logpdf_vec_f64 |  | scifort_genhyperbolic_logpdf_elementwise_f64 | genhyperbolic.logpdf |
| scifort_genhyperbolic_probability_bridge | genhyperbolic_logsf | scifort_genhyperbolic_logsf_f64 | scifort_genhyperbolic_logsf_vec_f64 |  | scifort_genhyperbolic_logsf_elementwise_f64 | genhyperbolic.logsf |
| scifort_genhyperbolic_probability_bridge | genhyperbolic_pdf | scifort_genhyperbolic_pdf_f64 | scifort_genhyperbolic_pdf_vec_f64 |  | scifort_genhyperbolic_pdf_elementwise_f64 | genhyperbolic.pdf |
| scifort_genhyperbolic_probability_bridge | genhyperbolic_ppf | scifort_genhyperbolic_ppf_f64 | scifort_genhyperbolic_ppf_vec_f64 |  | scifort_genhyperbolic_ppf_elementwise_f64 | genhyperbolic.ppf |
| scifort_genhyperbolic_probability_bridge | genhyperbolic_sf | scifort_genhyperbolic_sf_f64 | scifort_genhyperbolic_sf_vec_f64 |  | scifort_genhyperbolic_sf_elementwise_f64 | genhyperbolic.sf |
| scifort_geninvgauss_probability_bridge | geninvgauss_cdf | scifort_geninvgauss_cdf_f64 | scifort_geninvgauss_cdf_vec_f64 |  | scifort_geninvgauss_cdf_elementwise_f64 | geninvgauss.cdf |
| scifort_geninvgauss_probability_bridge | geninvgauss_isf | scifort_geninvgauss_isf_f64 | scifort_geninvgauss_isf_vec_f64 |  | scifort_geninvgauss_isf_elementwise_f64 | geninvgauss.isf |
| scifort_geninvgauss_probability_bridge | geninvgauss_logcdf | scifort_geninvgauss_logcdf_f64 | scifort_geninvgauss_logcdf_vec_f64 |  | scifort_geninvgauss_logcdf_elementwise_f64 | geninvgauss.logcdf |
| scifort_geninvgauss_probability_bridge | geninvgauss_logpdf | scifort_geninvgauss_logpdf_f64 | scifort_geninvgauss_logpdf_vec_f64 |  | scifort_geninvgauss_logpdf_elementwise_f64 | geninvgauss.logpdf |
| scifort_geninvgauss_probability_bridge | geninvgauss_logsf | scifort_geninvgauss_logsf_f64 | scifort_geninvgauss_logsf_vec_f64 |  | scifort_geninvgauss_logsf_elementwise_f64 | geninvgauss.logsf |
| scifort_geninvgauss_probability_bridge | geninvgauss_pdf | scifort_geninvgauss_pdf_f64 | scifort_geninvgauss_pdf_vec_f64 |  | scifort_geninvgauss_pdf_elementwise_f64 | geninvgauss.pdf |
| scifort_geninvgauss_probability_bridge | geninvgauss_ppf | scifort_geninvgauss_ppf_f64 | scifort_geninvgauss_ppf_vec_f64 |  | scifort_geninvgauss_ppf_elementwise_f64 | geninvgauss.ppf |
| scifort_geninvgauss_probability_bridge | geninvgauss_sf | scifort_geninvgauss_sf_f64 | scifort_geninvgauss_sf_vec_f64 |  | scifort_geninvgauss_sf_elementwise_f64 | geninvgauss.sf |
| scifort_genlogistic_probability_bridge | genlogistic_cdf | scifort_genlogistic_cdf_f64 | scifort_genlogistic_cdf_vec_f64 |  | scifort_genlogistic_cdf_elementwise_f64 | genlogistic.cdf |
| scifort_genlogistic_probability_bridge | genlogistic_isf | scifort_genlogistic_isf_f64 | scifort_genlogistic_isf_vec_f64 |  | scifort_genlogistic_isf_elementwise_f64 | genlogistic.isf |
| scifort_genlogistic_probability_bridge | genlogistic_logcdf | scifort_genlogistic_logcdf_f64 | scifort_genlogistic_logcdf_vec_f64 |  | scifort_genlogistic_logcdf_elementwise_f64 | genlogistic.logcdf |
| scifort_genlogistic_probability_bridge | genlogistic_logpdf | scifort_genlogistic_logpdf_f64 | scifort_genlogistic_logpdf_vec_f64 |  | scifort_genlogistic_logpdf_elementwise_f64 | genlogistic.logpdf |
| scifort_genlogistic_probability_bridge | genlogistic_logsf | scifort_genlogistic_logsf_f64 | scifort_genlogistic_logsf_vec_f64 |  | scifort_genlogistic_logsf_elementwise_f64 | genlogistic.logsf |
| scifort_genlogistic_probability_bridge | genlogistic_pdf | scifort_genlogistic_pdf_f64 | scifort_genlogistic_pdf_vec_f64 |  | scifort_genlogistic_pdf_elementwise_f64 | genlogistic.pdf |
| scifort_genlogistic_probability_bridge | genlogistic_ppf | scifort_genlogistic_ppf_f64 | scifort_genlogistic_ppf_vec_f64 |  | scifort_genlogistic_ppf_elementwise_f64 | genlogistic.ppf |
| scifort_genlogistic_probability_bridge | genlogistic_sf | scifort_genlogistic_sf_f64 | scifort_genlogistic_sf_vec_f64 |  | scifort_genlogistic_sf_elementwise_f64 | genlogistic.sf |
| scifort_gennorm_probability_bridge | gennorm_cdf | scifort_gennorm_cdf_f64 | scifort_gennorm_cdf_vec_f64 |  | scifort_gennorm_cdf_elementwise_f64 | gennorm.cdf |
| scifort_gennorm_probability_bridge | gennorm_isf | scifort_gennorm_isf_f64 | scifort_gennorm_isf_vec_f64 |  | scifort_gennorm_isf_elementwise_f64 | gennorm.isf |
| scifort_gennorm_probability_bridge | gennorm_logcdf | scifort_gennorm_logcdf_f64 | scifort_gennorm_logcdf_vec_f64 |  | scifort_gennorm_logcdf_elementwise_f64 | gennorm.logcdf |
| scifort_gennorm_probability_bridge | gennorm_logpdf | scifort_gennorm_logpdf_f64 | scifort_gennorm_logpdf_vec_f64 |  | scifort_gennorm_logpdf_elementwise_f64 | gennorm.logpdf |
| scifort_gennorm_probability_bridge | gennorm_logsf | scifort_gennorm_logsf_f64 | scifort_gennorm_logsf_vec_f64 |  | scifort_gennorm_logsf_elementwise_f64 | gennorm.logsf |
| scifort_gennorm_probability_bridge | gennorm_pdf | scifort_gennorm_pdf_f64 | scifort_gennorm_pdf_vec_f64 |  | scifort_gennorm_pdf_elementwise_f64 | gennorm.pdf |
| scifort_gennorm_probability_bridge | gennorm_ppf | scifort_gennorm_ppf_f64 | scifort_gennorm_ppf_vec_f64 |  | scifort_gennorm_ppf_elementwise_f64 | gennorm.ppf |
| scifort_gennorm_probability_bridge | gennorm_sf | scifort_gennorm_sf_f64 | scifort_gennorm_sf_vec_f64 |  | scifort_gennorm_sf_elementwise_f64 | gennorm.sf |
| scifort_genpareto_probability_bridge | genpareto_cdf | scifort_genpareto_cdf_f64 | scifort_genpareto_cdf_vec_f64 |  | scifort_genpareto_cdf_elementwise_f64 | genpareto.cdf |
| scifort_genpareto_probability_bridge | genpareto_isf | scifort_genpareto_isf_f64 | scifort_genpareto_isf_vec_f64 |  | scifort_genpareto_isf_elementwise_f64 | genpareto.isf |
| scifort_genpareto_probability_bridge | genpareto_logcdf | scifort_genpareto_logcdf_f64 | scifort_genpareto_logcdf_vec_f64 |  | scifort_genpareto_logcdf_elementwise_f64 | genpareto.logcdf |
| scifort_genpareto_probability_bridge | genpareto_logpdf | scifort_genpareto_logpdf_f64 | scifort_genpareto_logpdf_vec_f64 |  | scifort_genpareto_logpdf_elementwise_f64 | genpareto.logpdf |
| scifort_genpareto_probability_bridge | genpareto_logsf | scifort_genpareto_logsf_f64 | scifort_genpareto_logsf_vec_f64 |  | scifort_genpareto_logsf_elementwise_f64 | genpareto.logsf |
| scifort_genpareto_probability_bridge | genpareto_pdf | scifort_genpareto_pdf_f64 | scifort_genpareto_pdf_vec_f64 |  | scifort_genpareto_pdf_elementwise_f64 | genpareto.pdf |
| scifort_genpareto_probability_bridge | genpareto_ppf | scifort_genpareto_ppf_f64 | scifort_genpareto_ppf_vec_f64 |  | scifort_genpareto_ppf_elementwise_f64 | genpareto.ppf |
| scifort_genpareto_probability_bridge | genpareto_sf | scifort_genpareto_sf_f64 | scifort_genpareto_sf_vec_f64 |  | scifort_genpareto_sf_elementwise_f64 | genpareto.sf |
| scifort_geometric_probability_bridge | geometric_cdf | scifort_geometric_cdf_f64 | scifort_geometric_cdf_vec_f64 |  | scifort_geometric_cdf_elementwise_f64 | geometric.cdf |
| scifort_geometric_probability_bridge | geometric_isf | scifort_geometric_isf_f64 | scifort_geometric_isf_vec_f64 |  | scifort_geometric_isf_elementwise_f64 | geometric.isf |
| scifort_geometric_probability_bridge | geometric_logcdf | scifort_geometric_logcdf_f64 | scifort_geometric_logcdf_vec_f64 |  | scifort_geometric_logcdf_elementwise_f64 | geometric.logcdf |
| scifort_geometric_probability_bridge | geometric_logpmf | scifort_geometric_logpmf_f64 | scifort_geometric_logpmf_vec_f64 |  | scifort_geometric_logpmf_elementwise_f64 | geometric.logpmf |
| scifort_geometric_probability_bridge | geometric_logsf | scifort_geometric_logsf_f64 | scifort_geometric_logsf_vec_f64 |  | scifort_geometric_logsf_elementwise_f64 | geometric.logsf |
| scifort_geometric_probability_bridge | geometric_pmf | scifort_geometric_pmf_f64 | scifort_geometric_pmf_vec_f64 |  | scifort_geometric_pmf_elementwise_f64 | geometric.pmf |
| scifort_geometric_probability_bridge | geometric_ppf | scifort_geometric_ppf_f64 | scifort_geometric_ppf_vec_f64 |  | scifort_geometric_ppf_elementwise_f64 | geometric.ppf |
| scifort_geometric_probability_bridge | geometric_sf | scifort_geometric_sf_f64 | scifort_geometric_sf_vec_f64 |  | scifort_geometric_sf_elementwise_f64 | geometric.sf |
| scifort_gibrat_probability_bridge | gibrat_cdf | scifort_gibrat_cdf_f64 | scifort_gibrat_cdf_vec_f64 |  | scifort_gibrat_cdf_elementwise_f64 | gibrat.cdf |
| scifort_gibrat_probability_bridge | gibrat_isf | scifort_gibrat_isf_f64 | scifort_gibrat_isf_vec_f64 |  | scifort_gibrat_isf_elementwise_f64 | gibrat.isf |
| scifort_gibrat_probability_bridge | gibrat_logcdf | scifort_gibrat_logcdf_f64 | scifort_gibrat_logcdf_vec_f64 |  | scifort_gibrat_logcdf_elementwise_f64 | gibrat.logcdf |
| scifort_gibrat_probability_bridge | gibrat_logpdf | scifort_gibrat_logpdf_f64 | scifort_gibrat_logpdf_vec_f64 |  | scifort_gibrat_logpdf_elementwise_f64 | gibrat.logpdf |
| scifort_gibrat_probability_bridge | gibrat_logsf | scifort_gibrat_logsf_f64 | scifort_gibrat_logsf_vec_f64 |  | scifort_gibrat_logsf_elementwise_f64 | gibrat.logsf |
| scifort_gibrat_probability_bridge | gibrat_pdf | scifort_gibrat_pdf_f64 | scifort_gibrat_pdf_vec_f64 |  | scifort_gibrat_pdf_elementwise_f64 | gibrat.pdf |
| scifort_gibrat_probability_bridge | gibrat_ppf | scifort_gibrat_ppf_f64 | scifort_gibrat_ppf_vec_f64 |  | scifort_gibrat_ppf_elementwise_f64 | gibrat.ppf |
| scifort_gibrat_probability_bridge | gibrat_sf | scifort_gibrat_sf_f64 | scifort_gibrat_sf_vec_f64 |  | scifort_gibrat_sf_elementwise_f64 | gibrat.sf |
| scifort_gompertz_probability_bridge | gompertz_cdf | scifort_gompertz_cdf_f64 | scifort_gompertz_cdf_vec_f64 |  | scifort_gompertz_cdf_elementwise_f64 | gompertz.cdf |
| scifort_gompertz_probability_bridge | gompertz_isf | scifort_gompertz_isf_f64 | scifort_gompertz_isf_vec_f64 |  | scifort_gompertz_isf_elementwise_f64 | gompertz.isf |
| scifort_gompertz_probability_bridge | gompertz_logcdf | scifort_gompertz_logcdf_f64 | scifort_gompertz_logcdf_vec_f64 |  | scifort_gompertz_logcdf_elementwise_f64 | gompertz.logcdf |
| scifort_gompertz_probability_bridge | gompertz_logpdf | scifort_gompertz_logpdf_f64 | scifort_gompertz_logpdf_vec_f64 |  | scifort_gompertz_logpdf_elementwise_f64 | gompertz.logpdf |
| scifort_gompertz_probability_bridge | gompertz_logsf | scifort_gompertz_logsf_f64 | scifort_gompertz_logsf_vec_f64 |  | scifort_gompertz_logsf_elementwise_f64 | gompertz.logsf |
| scifort_gompertz_probability_bridge | gompertz_pdf | scifort_gompertz_pdf_f64 | scifort_gompertz_pdf_vec_f64 |  | scifort_gompertz_pdf_elementwise_f64 | gompertz.pdf |
| scifort_gompertz_probability_bridge | gompertz_ppf | scifort_gompertz_ppf_f64 | scifort_gompertz_ppf_vec_f64 |  | scifort_gompertz_ppf_elementwise_f64 | gompertz.ppf |
| scifort_gompertz_probability_bridge | gompertz_sf | scifort_gompertz_sf_f64 | scifort_gompertz_sf_vec_f64 |  | scifort_gompertz_sf_elementwise_f64 | gompertz.sf |
| scifort_graph_bipartite_bridge | bipartite_from_csgraph |  |  | scifort_graph_bipartite_from_csgraph |  | graph_bipartite.bipartite_from_csgraph |
| scifort_graph_bipartite_bridge | bipartite_from_dense |  |  | scifort_graph_bipartite_from_dense |  | graph_bipartite.bipartite_from_dense |
| scifort_graph_bipartite_bridge | bipartite_from_edges |  |  | scifort_graph_bipartite_from_edges |  | graph_bipartite.bipartite_from_edges |
| scifort_graph_bipartite_bridge | maximum_bipartite_matching |  |  | scifort_graph_maximum_bipartite_matching |  | graph_bipartite.maximum_bipartite_matching |
| scifort_graph_bipartite_bridge | min_weight_full_bipartite_matching |  |  | scifort_graph_min_weight_full_bipartite_matching |  | graph_bipartite.min_weight_full_bipartite_matching |
| scifort_graph_bipartite_bridge | minimum_weight_full_bipartite_matching |  |  | scifort_graph_minimum_weight_full_bipartite_matching |  | graph_bipartite.minimum_weight_full_bipartite_matching |
| scifort_graph_bipartite_bridge | structural_rank |  |  | scifort_graph_structural_rank |  | graph_bipartite.structural_rank |
| scifort_graph_bipartite_bridge | valid_bipartite_graph |  |  | scifort_graph_valid_bipartite_graph |  | graph_bipartite.valid_bipartite_graph |
| scifort_graph_bipartite_bridge | valid_weighted_bipartite_graph |  |  | scifort_graph_valid_weighted_bipartite_graph |  | graph_bipartite.valid_weighted_bipartite_graph |
| scifort_graph_bipartite_bridge | weighted_bipartite_from_csgraph |  |  | scifort_graph_weighted_bipartite_from_csgraph |  | graph_bipartite.weighted_bipartite_from_csgraph |
| scifort_graph_bipartite_bridge | weighted_bipartite_from_dense |  |  | scifort_graph_weighted_bipartite_from_dense |  | graph_bipartite.weighted_bipartite_from_dense |
| scifort_graph_bipartite_bridge | weighted_bipartite_from_edges |  |  | scifort_graph_weighted_bipartite_from_edges |  | graph_bipartite.weighted_bipartite_from_edges |
| scifort_graph_core_bridge | breadth_first_order |  |  | scifort_graph_breadth_first_order |  | graph_core.breadth_first_order |
| scifort_graph_core_bridge | breadth_first_tree |  |  | scifort_graph_breadth_first_tree |  | graph_core.breadth_first_tree |
| scifort_graph_core_bridge | connected_components |  |  | scifort_graph_connected_components |  | graph_core.connected_components |
| scifort_graph_core_bridge | csgraph_from_dense |  |  | scifort_graph_csgraph_from_dense |  | graph_core.csgraph_from_dense |
| scifort_graph_core_bridge | csgraph_from_edges |  |  | scifort_graph_csgraph_from_edges |  | graph_core.csgraph_from_edges |
| scifort_graph_core_bridge | csgraph_to_dense |  |  | scifort_graph_csgraph_to_dense |  | graph_core.csgraph_to_dense |
| scifort_graph_core_bridge | depth_first_order |  |  | scifort_graph_depth_first_order |  | graph_core.depth_first_order |
| scifort_graph_core_bridge | depth_first_tree |  |  | scifort_graph_depth_first_tree |  | graph_core.depth_first_tree |
| scifort_graph_core_bridge | laplacian |  |  | scifort_graph_laplacian |  | graph_core.laplacian |
| scifort_graph_core_bridge | laplacian_sparse |  |  | scifort_graph_laplacian_sparse |  | graph_core.laplacian_sparse |
| scifort_graph_core_bridge | maximum_flow |  |  | scifort_graph_maximum_flow |  | graph_core.maximum_flow |
| scifort_graph_core_bridge | minimum_spanning_tree |  |  | scifort_graph_minimum_spanning_tree |  | graph_core.minimum_spanning_tree |
| scifort_graph_core_bridge | reverse_cuthill_mckee |  |  | scifort_graph_reverse_cuthill_mckee |  | graph_core.reverse_cuthill_mckee |
| scifort_graph_core_bridge | valid_csgraph |  |  | scifort_graph_valid_csgraph |  | graph_core.valid_csgraph |
| scifort_graph_fields_bridge | bipartite_from_fields |  |  | scifort_graph_bipartite_from_fields |  | graph_fields.bipartite_from_fields |
| scifort_graph_fields_bridge | bipartite_indices |  |  | scifort_graph_bipartite_indices |  | graph_fields.bipartite_indices |
| scifort_graph_fields_bridge | bipartite_indptr |  |  | scifort_graph_bipartite_indptr |  | graph_fields.bipartite_indptr |
| scifort_graph_fields_bridge | bipartite_n_cols |  |  | scifort_graph_bipartite_n_cols |  | graph_fields.bipartite_n_cols |
| scifort_graph_fields_bridge | bipartite_n_rows |  |  | scifort_graph_bipartite_n_rows |  | graph_fields.bipartite_n_rows |
| scifort_graph_fields_bridge | csr_data |  |  | scifort_graph_csr_data |  | graph_fields.csr_data |
| scifort_graph_fields_bridge | csr_from_fields |  |  | scifort_graph_csr_from_fields |  | graph_fields.csr_from_fields |
| scifort_graph_fields_bridge | csr_indices |  |  | scifort_graph_csr_indices |  | graph_fields.csr_indices |
| scifort_graph_fields_bridge | csr_indptr |  |  | scifort_graph_csr_indptr |  | graph_fields.csr_indptr |
| scifort_graph_fields_bridge | csr_n |  |  | scifort_graph_csr_n |  | graph_fields.csr_n |
| scifort_graph_fields_bridge | weighted_data |  |  | scifort_graph_weighted_data |  | graph_fields.weighted_data |
| scifort_graph_fields_bridge | weighted_from_fields |  |  | scifort_graph_weighted_from_fields |  | graph_fields.weighted_from_fields |
| scifort_graph_fields_bridge | weighted_indices |  |  | scifort_graph_weighted_indices |  | graph_fields.weighted_indices |
| scifort_graph_fields_bridge | weighted_indptr |  |  | scifort_graph_weighted_indptr |  | graph_fields.weighted_indptr |
| scifort_graph_fields_bridge | weighted_n_cols |  |  | scifort_graph_weighted_n_cols |  | graph_fields.weighted_n_cols |
| scifort_graph_fields_bridge | weighted_n_rows |  |  | scifort_graph_weighted_n_rows |  | graph_fields.weighted_n_rows |
| scifort_graph_ownership | bipartite_create |  |  | scifort_graph_bipartite_create |  | graph_ownership.bipartite_create |
| scifort_graph_ownership | bipartite_destroy |  |  | scifort_graph_bipartite_destroy |  | graph_ownership.bipartite_destroy |
| scifort_graph_ownership | csr_create |  |  | scifort_graph_csr_create |  | graph_ownership.csr_create |
| scifort_graph_ownership | csr_destroy |  |  | scifort_graph_csr_destroy |  | graph_ownership.csr_destroy |
| scifort_graph_ownership | fb_owned_box_bipartite |  |  |  |  |  |
| scifort_graph_ownership | fb_owned_box_csr |  |  |  |  |  |
| scifort_graph_ownership | fb_owned_box_weighted |  |  |  |  |  |
| scifort_graph_ownership | fb_owned_type_bipartite |  |  |  |  |  |
| scifort_graph_ownership | fb_owned_type_csr |  |  |  |  |  |
| scifort_graph_ownership | fb_owned_type_weighted |  |  |  |  |  |
| scifort_graph_ownership | weighted_create |  |  | scifort_graph_weighted_create |  | graph_ownership.weighted_create |
| scifort_graph_ownership | weighted_destroy |  |  | scifort_graph_weighted_destroy |  | graph_ownership.weighted_destroy |
| scifort_graph_paths_bridge | bellman_ford |  |  | scifort_graph_bellman_ford |  | graph_paths.bellman_ford |
| scifort_graph_paths_bridge | dijkstra |  |  | scifort_graph_dijkstra |  | graph_paths.dijkstra |
| scifort_graph_paths_bridge | floyd_warshall |  |  | scifort_graph_floyd_warshall |  | graph_paths.floyd_warshall |
| scifort_graph_paths_bridge | johnson |  |  | scifort_graph_johnson |  | graph_paths.johnson |
| scifort_graph_paths_bridge | path_from_predecessors |  |  | scifort_graph_path_from_predecessors |  | graph_paths.path_from_predecessors |
| scifort_graph_paths_bridge | reconstruct_path |  |  | scifort_graph_reconstruct_path |  | graph_paths.reconstruct_path |
| scifort_graph_paths_bridge | shortest_path |  |  | scifort_graph_shortest_path |  | graph_paths.shortest_path |
| scifort_graph_paths_bridge | yen |  |  | scifort_graph_yen |  | graph_paths.yen |
| scifort_gumbel_l_probability_bridge | gumbel_l_cdf | scifort_gumbel_l_cdf_f64 | scifort_gumbel_l_cdf_vec_f64 |  | scifort_gumbel_l_cdf_elementwise_f64 | gumbel_l.cdf |
| scifort_gumbel_l_probability_bridge | gumbel_l_isf | scifort_gumbel_l_isf_f64 | scifort_gumbel_l_isf_vec_f64 |  | scifort_gumbel_l_isf_elementwise_f64 | gumbel_l.isf |
| scifort_gumbel_l_probability_bridge | gumbel_l_logcdf | scifort_gumbel_l_logcdf_f64 | scifort_gumbel_l_logcdf_vec_f64 |  | scifort_gumbel_l_logcdf_elementwise_f64 | gumbel_l.logcdf |
| scifort_gumbel_l_probability_bridge | gumbel_l_logpdf | scifort_gumbel_l_logpdf_f64 | scifort_gumbel_l_logpdf_vec_f64 |  | scifort_gumbel_l_logpdf_elementwise_f64 | gumbel_l.logpdf |
| scifort_gumbel_l_probability_bridge | gumbel_l_logsf | scifort_gumbel_l_logsf_f64 | scifort_gumbel_l_logsf_vec_f64 |  | scifort_gumbel_l_logsf_elementwise_f64 | gumbel_l.logsf |
| scifort_gumbel_l_probability_bridge | gumbel_l_pdf | scifort_gumbel_l_pdf_f64 | scifort_gumbel_l_pdf_vec_f64 |  | scifort_gumbel_l_pdf_elementwise_f64 | gumbel_l.pdf |
| scifort_gumbel_l_probability_bridge | gumbel_l_ppf | scifort_gumbel_l_ppf_f64 | scifort_gumbel_l_ppf_vec_f64 |  | scifort_gumbel_l_ppf_elementwise_f64 | gumbel_l.ppf |
| scifort_gumbel_l_probability_bridge | gumbel_l_sf | scifort_gumbel_l_sf_f64 | scifort_gumbel_l_sf_vec_f64 |  | scifort_gumbel_l_sf_elementwise_f64 | gumbel_l.sf |
| scifort_gumbel_r_probability_bridge | gumbel_r_cdf | scifort_gumbel_r_cdf_f64 | scifort_gumbel_r_cdf_vec_f64 |  | scifort_gumbel_r_cdf_elementwise_f64 | gumbel_r.cdf |
| scifort_gumbel_r_probability_bridge | gumbel_r_isf | scifort_gumbel_r_isf_f64 | scifort_gumbel_r_isf_vec_f64 |  | scifort_gumbel_r_isf_elementwise_f64 | gumbel_r.isf |
| scifort_gumbel_r_probability_bridge | gumbel_r_logcdf | scifort_gumbel_r_logcdf_f64 | scifort_gumbel_r_logcdf_vec_f64 |  | scifort_gumbel_r_logcdf_elementwise_f64 | gumbel_r.logcdf |
| scifort_gumbel_r_probability_bridge | gumbel_r_logpdf | scifort_gumbel_r_logpdf_f64 | scifort_gumbel_r_logpdf_vec_f64 |  | scifort_gumbel_r_logpdf_elementwise_f64 | gumbel_r.logpdf |
| scifort_gumbel_r_probability_bridge | gumbel_r_logsf | scifort_gumbel_r_logsf_f64 | scifort_gumbel_r_logsf_vec_f64 |  | scifort_gumbel_r_logsf_elementwise_f64 | gumbel_r.logsf |
| scifort_gumbel_r_probability_bridge | gumbel_r_pdf | scifort_gumbel_r_pdf_f64 | scifort_gumbel_r_pdf_vec_f64 |  | scifort_gumbel_r_pdf_elementwise_f64 | gumbel_r.pdf |
| scifort_gumbel_r_probability_bridge | gumbel_r_ppf | scifort_gumbel_r_ppf_f64 | scifort_gumbel_r_ppf_vec_f64 |  | scifort_gumbel_r_ppf_elementwise_f64 | gumbel_r.ppf |
| scifort_gumbel_r_probability_bridge | gumbel_r_sf | scifort_gumbel_r_sf_f64 | scifort_gumbel_r_sf_vec_f64 |  | scifort_gumbel_r_sf_elementwise_f64 | gumbel_r.sf |
| scifort_halfcauchy_probability_bridge | halfcauchy_cdf | scifort_halfcauchy_cdf_f64 | scifort_halfcauchy_cdf_vec_f64 |  | scifort_halfcauchy_cdf_elementwise_f64 | halfcauchy.cdf |
| scifort_halfcauchy_probability_bridge | halfcauchy_isf | scifort_halfcauchy_isf_f64 | scifort_halfcauchy_isf_vec_f64 |  | scifort_halfcauchy_isf_elementwise_f64 | halfcauchy.isf |
| scifort_halfcauchy_probability_bridge | halfcauchy_logcdf | scifort_halfcauchy_logcdf_f64 | scifort_halfcauchy_logcdf_vec_f64 |  | scifort_halfcauchy_logcdf_elementwise_f64 | halfcauchy.logcdf |
| scifort_halfcauchy_probability_bridge | halfcauchy_logpdf | scifort_halfcauchy_logpdf_f64 | scifort_halfcauchy_logpdf_vec_f64 |  | scifort_halfcauchy_logpdf_elementwise_f64 | halfcauchy.logpdf |
| scifort_halfcauchy_probability_bridge | halfcauchy_logsf | scifort_halfcauchy_logsf_f64 | scifort_halfcauchy_logsf_vec_f64 |  | scifort_halfcauchy_logsf_elementwise_f64 | halfcauchy.logsf |
| scifort_halfcauchy_probability_bridge | halfcauchy_pdf | scifort_halfcauchy_pdf_f64 | scifort_halfcauchy_pdf_vec_f64 |  | scifort_halfcauchy_pdf_elementwise_f64 | halfcauchy.pdf |
| scifort_halfcauchy_probability_bridge | halfcauchy_ppf | scifort_halfcauchy_ppf_f64 | scifort_halfcauchy_ppf_vec_f64 |  | scifort_halfcauchy_ppf_elementwise_f64 | halfcauchy.ppf |
| scifort_halfcauchy_probability_bridge | halfcauchy_sf | scifort_halfcauchy_sf_f64 | scifort_halfcauchy_sf_vec_f64 |  | scifort_halfcauchy_sf_elementwise_f64 | halfcauchy.sf |
| scifort_halfgennorm_probability_bridge | halfgennorm_cdf | scifort_halfgennorm_cdf_f64 | scifort_halfgennorm_cdf_vec_f64 |  | scifort_halfgennorm_cdf_elementwise_f64 | halfgennorm.cdf |
| scifort_halfgennorm_probability_bridge | halfgennorm_isf | scifort_halfgennorm_isf_f64 | scifort_halfgennorm_isf_vec_f64 |  | scifort_halfgennorm_isf_elementwise_f64 | halfgennorm.isf |
| scifort_halfgennorm_probability_bridge | halfgennorm_logcdf | scifort_halfgennorm_logcdf_f64 | scifort_halfgennorm_logcdf_vec_f64 |  | scifort_halfgennorm_logcdf_elementwise_f64 | halfgennorm.logcdf |
| scifort_halfgennorm_probability_bridge | halfgennorm_logpdf | scifort_halfgennorm_logpdf_f64 | scifort_halfgennorm_logpdf_vec_f64 |  | scifort_halfgennorm_logpdf_elementwise_f64 | halfgennorm.logpdf |
| scifort_halfgennorm_probability_bridge | halfgennorm_logsf | scifort_halfgennorm_logsf_f64 | scifort_halfgennorm_logsf_vec_f64 |  | scifort_halfgennorm_logsf_elementwise_f64 | halfgennorm.logsf |
| scifort_halfgennorm_probability_bridge | halfgennorm_pdf | scifort_halfgennorm_pdf_f64 | scifort_halfgennorm_pdf_vec_f64 |  | scifort_halfgennorm_pdf_elementwise_f64 | halfgennorm.pdf |
| scifort_halfgennorm_probability_bridge | halfgennorm_ppf | scifort_halfgennorm_ppf_f64 | scifort_halfgennorm_ppf_vec_f64 |  | scifort_halfgennorm_ppf_elementwise_f64 | halfgennorm.ppf |
| scifort_halfgennorm_probability_bridge | halfgennorm_sf | scifort_halfgennorm_sf_f64 | scifort_halfgennorm_sf_vec_f64 |  | scifort_halfgennorm_sf_elementwise_f64 | halfgennorm.sf |
| scifort_halflogistic_probability_bridge | halflogistic_cdf | scifort_halflogistic_cdf_f64 | scifort_halflogistic_cdf_vec_f64 |  | scifort_halflogistic_cdf_elementwise_f64 | halflogistic.cdf |
| scifort_halflogistic_probability_bridge | halflogistic_isf | scifort_halflogistic_isf_f64 | scifort_halflogistic_isf_vec_f64 |  | scifort_halflogistic_isf_elementwise_f64 | halflogistic.isf |
| scifort_halflogistic_probability_bridge | halflogistic_logcdf | scifort_halflogistic_logcdf_f64 | scifort_halflogistic_logcdf_vec_f64 |  | scifort_halflogistic_logcdf_elementwise_f64 | halflogistic.logcdf |
| scifort_halflogistic_probability_bridge | halflogistic_logpdf | scifort_halflogistic_logpdf_f64 | scifort_halflogistic_logpdf_vec_f64 |  | scifort_halflogistic_logpdf_elementwise_f64 | halflogistic.logpdf |
| scifort_halflogistic_probability_bridge | halflogistic_logsf | scifort_halflogistic_logsf_f64 | scifort_halflogistic_logsf_vec_f64 |  | scifort_halflogistic_logsf_elementwise_f64 | halflogistic.logsf |
| scifort_halflogistic_probability_bridge | halflogistic_pdf | scifort_halflogistic_pdf_f64 | scifort_halflogistic_pdf_vec_f64 |  | scifort_halflogistic_pdf_elementwise_f64 | halflogistic.pdf |
| scifort_halflogistic_probability_bridge | halflogistic_ppf | scifort_halflogistic_ppf_f64 | scifort_halflogistic_ppf_vec_f64 |  | scifort_halflogistic_ppf_elementwise_f64 | halflogistic.ppf |
| scifort_halflogistic_probability_bridge | halflogistic_sf | scifort_halflogistic_sf_f64 | scifort_halflogistic_sf_vec_f64 |  | scifort_halflogistic_sf_elementwise_f64 | halflogistic.sf |
| scifort_halfnorm_probability_bridge | halfnorm_cdf | scifort_halfnorm_cdf_f64 | scifort_halfnorm_cdf_vec_f64 |  | scifort_halfnorm_cdf_elementwise_f64 | halfnorm.cdf |
| scifort_halfnorm_probability_bridge | halfnorm_isf | scifort_halfnorm_isf_f64 | scifort_halfnorm_isf_vec_f64 |  | scifort_halfnorm_isf_elementwise_f64 | halfnorm.isf |
| scifort_halfnorm_probability_bridge | halfnorm_logcdf | scifort_halfnorm_logcdf_f64 | scifort_halfnorm_logcdf_vec_f64 |  | scifort_halfnorm_logcdf_elementwise_f64 | halfnorm.logcdf |
| scifort_halfnorm_probability_bridge | halfnorm_logpdf | scifort_halfnorm_logpdf_f64 | scifort_halfnorm_logpdf_vec_f64 |  | scifort_halfnorm_logpdf_elementwise_f64 | halfnorm.logpdf |
| scifort_halfnorm_probability_bridge | halfnorm_logsf | scifort_halfnorm_logsf_f64 | scifort_halfnorm_logsf_vec_f64 |  | scifort_halfnorm_logsf_elementwise_f64 | halfnorm.logsf |
| scifort_halfnorm_probability_bridge | halfnorm_pdf | scifort_halfnorm_pdf_f64 | scifort_halfnorm_pdf_vec_f64 |  | scifort_halfnorm_pdf_elementwise_f64 | halfnorm.pdf |
| scifort_halfnorm_probability_bridge | halfnorm_ppf | scifort_halfnorm_ppf_f64 | scifort_halfnorm_ppf_vec_f64 |  | scifort_halfnorm_ppf_elementwise_f64 | halfnorm.ppf |
| scifort_halfnorm_probability_bridge | halfnorm_sf | scifort_halfnorm_sf_f64 | scifort_halfnorm_sf_vec_f64 |  | scifort_halfnorm_sf_elementwise_f64 | halfnorm.sf |
| scifort_hankel_values_bridge | values_h1vp_array |  |  | scifort_h1vp_array_f64 |  | hankel_values.h1vp_array |
| scifort_hankel_values_bridge | values_h2vp_array |  |  | scifort_h2vp_array_f64 |  | hankel_values.h2vp_array |
| scifort_hankel_values_bridge | values_hankel1_array |  |  | scifort_hankel1_array_f64 |  | hankel_values.hankel1_array |
| scifort_hankel_values_bridge | values_hankel1e_array |  |  | scifort_hankel1e_array_f64 |  | hankel_values.hankel1e_array |
| scifort_hankel_values_bridge | values_hankel2_array |  |  | scifort_hankel2_array_f64 |  | hankel_values.hankel2_array |
| scifort_hankel_values_bridge | values_hankel2e_array |  |  | scifort_hankel2e_array_f64 |  | hankel_values.hankel2e_array |
| scifort_hypergeom_probability_bridge | hypergeom_cdf | scifort_hypergeom_cdf_f64 | scifort_hypergeom_cdf_vec_f64 |  | scifort_hypergeom_cdf_elementwise_f64 | hypergeom.cdf |
| scifort_hypergeom_probability_bridge | hypergeom_isf | scifort_hypergeom_isf_f64 | scifort_hypergeom_isf_vec_f64 |  | scifort_hypergeom_isf_elementwise_f64 | hypergeom.isf |
| scifort_hypergeom_probability_bridge | hypergeom_logcdf | scifort_hypergeom_logcdf_f64 | scifort_hypergeom_logcdf_vec_f64 |  | scifort_hypergeom_logcdf_elementwise_f64 | hypergeom.logcdf |
| scifort_hypergeom_probability_bridge | hypergeom_logpmf | scifort_hypergeom_logpmf_f64 | scifort_hypergeom_logpmf_vec_f64 |  | scifort_hypergeom_logpmf_elementwise_f64 | hypergeom.logpmf |
| scifort_hypergeom_probability_bridge | hypergeom_logsf | scifort_hypergeom_logsf_f64 | scifort_hypergeom_logsf_vec_f64 |  | scifort_hypergeom_logsf_elementwise_f64 | hypergeom.logsf |
| scifort_hypergeom_probability_bridge | hypergeom_pmf | scifort_hypergeom_pmf_f64 | scifort_hypergeom_pmf_vec_f64 |  | scifort_hypergeom_pmf_elementwise_f64 | hypergeom.pmf |
| scifort_hypergeom_probability_bridge | hypergeom_ppf | scifort_hypergeom_ppf_f64 | scifort_hypergeom_ppf_vec_f64 |  | scifort_hypergeom_ppf_elementwise_f64 | hypergeom.ppf |
| scifort_hypergeom_probability_bridge | hypergeom_sf | scifort_hypergeom_sf_f64 | scifort_hypergeom_sf_vec_f64 |  | scifort_hypergeom_sf_elementwise_f64 | hypergeom.sf |
| scifort_hypothesis_bridge | slices_mannwhitneyu |  |  | scifort_mannwhitneyu_slices_f64 |  | hypothesis_slices.mannwhitneyu |
| scifort_hypothesis_bridge | slices_pearsonr |  |  | scifort_pearsonr_slices_f64 |  | hypothesis_slices.pearsonr |
| scifort_hypothesis_bridge | slices_spearmanr |  |  | scifort_spearmanr_slices_f64 |  | hypothesis_slices.spearmanr |
| scifort_hypothesis_bridge | slices_ttest_1samp |  |  | scifort_ttest_1samp_slices_f64 |  | hypothesis_slices.ttest_1samp |
| scifort_hypothesis_bridge | slices_ttest_ind |  |  | scifort_ttest_ind_slices_f64 |  | hypothesis_slices.ttest_ind |
| scifort_hypothesis_bridge | slices_ttest_ind_from_stats |  |  | scifort_ttest_ind_from_stats_slices_f64 |  | hypothesis_slices.ttest_ind_from_stats |
| scifort_hypothesis_bridge | slices_ttest_rel |  |  | scifort_ttest_rel_slices_f64 |  | hypothesis_slices.ttest_rel |
| scifort_hypothesis_cdf_bridge | callbacks_cramervonmises |  |  | scifort_cramervonmises_cdf_callback_slices_f64 |  | hypothesis_cdf_callbacks.cramervonmises |
| scifort_hypothesis_cdf_bridge | callbacks_ks_1samp |  |  | scifort_ks_1samp_cdf_callback_slices_f64 |  | hypothesis_cdf_callbacks.ks_1samp |
| scifort_hypothesis_cdf_bridge | callbacks_kstest |  |  | scifort_kstest_cdf_callback_slices_f64 |  | hypothesis_cdf_callbacks.kstest |
| scifort_hypothesis_edf_bridge | slices_cramervonmises |  |  | scifort_cramervonmises_slices_f64 |  | hypothesis_slices.cramervonmises |
| scifort_hypothesis_edf_bridge | slices_cramervonmises_2samp |  |  | scifort_cramervonmises_2samp_slices_f64 |  | hypothesis_slices.cramervonmises_2samp |
| scifort_hypothesis_edf_bridge | slices_goodness_of_fit |  |  | scifort_goodness_of_fit_slices_f64 |  | hypothesis_slices.goodness_of_fit |
| scifort_hypothesis_edf_bridge | slices_ks_1samp |  |  | scifort_ks_1samp_slices_f64 |  | hypothesis_slices.ks_1samp |
| scifort_hypothesis_edf_bridge | slices_ks_2samp |  |  | scifort_ks_2samp_slices_f64 |  | hypothesis_slices.ks_2samp |
| scifort_hypothesis_edf_bridge | slices_obrientransform |  |  | scifort_obrientransform_slices_f64 |  | hypothesis_slices.obrientransform |
| scifort_hypothesis_extended_bridge | slices_chi2_contingency |  |  | scifort_chi2_contingency_slices_f64 |  | hypothesis_slices.chi2_contingency |
| scifort_hypothesis_extended_bridge | slices_chisquare |  |  | scifort_chisquare_slices_f64 |  | hypothesis_slices.chisquare |
| scifort_hypothesis_extended_bridge | slices_fisher_exact |  |  | scifort_fisher_exact_slices_f64 |  | hypothesis_slices.fisher_exact |
| scifort_hypothesis_extended_bridge | slices_power_divergence |  |  | scifort_power_divergence_slices_f64 |  | hypothesis_slices.power_divergence |
| scifort_hypothesis_extended_bridge | slices_ranksums |  |  | scifort_ranksums_slices_f64 |  | hypothesis_slices.ranksums |
| scifort_hypothesis_extended_bridge | slices_wilcoxon |  |  | scifort_wilcoxon_slices_f64 |  | hypothesis_slices.wilcoxon |
| scifort_hypothesis_groups_bridge | slices_bartlett |  |  | scifort_bartlett_slices_f64 |  | hypothesis_slices.bartlett |
| scifort_hypothesis_groups_bridge | slices_f_oneway |  |  | scifort_f_oneway_slices_f64 |  | hypothesis_slices.f_oneway |
| scifort_hypothesis_groups_bridge | slices_fligner |  |  | scifort_fligner_slices_f64 |  | hypothesis_slices.fligner |
| scifort_hypothesis_groups_bridge | slices_friedmanchisquare |  |  | scifort_friedmanchisquare_slices_f64 |  | hypothesis_slices.friedmanchisquare |
| scifort_hypothesis_groups_bridge | slices_kruskal |  |  | scifort_kruskal_slices_f64 |  | hypothesis_slices.kruskal |
| scifort_hypothesis_groups_bridge | slices_levene |  |  | scifort_levene_slices_f64 |  | hypothesis_slices.levene |
| scifort_hypothesis_normality_bridge | slices_anderson |  |  | scifort_anderson_slices_f64 |  | hypothesis_slices.anderson |
| scifort_hypothesis_normality_bridge | slices_jarque_bera |  |  | scifort_jarque_bera_slices_f64 |  | hypothesis_slices.jarque_bera |
| scifort_hypothesis_normality_bridge | slices_kurtosistest |  |  | scifort_kurtosistest_slices_f64 |  | hypothesis_slices.kurtosistest |
| scifort_hypothesis_normality_bridge | slices_normaltest |  |  | scifort_normaltest_slices_f64 |  | hypothesis_slices.normaltest |
| scifort_hypothesis_normality_bridge | slices_shapiro |  |  | scifort_shapiro_slices_f64 |  | hypothesis_slices.shapiro |
| scifort_hypothesis_normality_bridge | slices_skewtest |  |  | scifort_skewtest_slices_f64 |  | hypothesis_slices.skewtest |
| scifort_hypsecant_probability_bridge | hypsecant_cdf | scifort_hypsecant_cdf_f64 | scifort_hypsecant_cdf_vec_f64 |  | scifort_hypsecant_cdf_elementwise_f64 | hypsecant.cdf |
| scifort_hypsecant_probability_bridge | hypsecant_isf | scifort_hypsecant_isf_f64 | scifort_hypsecant_isf_vec_f64 |  | scifort_hypsecant_isf_elementwise_f64 | hypsecant.isf |
| scifort_hypsecant_probability_bridge | hypsecant_logcdf | scifort_hypsecant_logcdf_f64 | scifort_hypsecant_logcdf_vec_f64 |  | scifort_hypsecant_logcdf_elementwise_f64 | hypsecant.logcdf |
| scifort_hypsecant_probability_bridge | hypsecant_logpdf | scifort_hypsecant_logpdf_f64 | scifort_hypsecant_logpdf_vec_f64 |  | scifort_hypsecant_logpdf_elementwise_f64 | hypsecant.logpdf |
| scifort_hypsecant_probability_bridge | hypsecant_logsf | scifort_hypsecant_logsf_f64 | scifort_hypsecant_logsf_vec_f64 |  | scifort_hypsecant_logsf_elementwise_f64 | hypsecant.logsf |
| scifort_hypsecant_probability_bridge | hypsecant_pdf | scifort_hypsecant_pdf_f64 | scifort_hypsecant_pdf_vec_f64 |  | scifort_hypsecant_pdf_elementwise_f64 | hypsecant.pdf |
| scifort_hypsecant_probability_bridge | hypsecant_ppf | scifort_hypsecant_ppf_f64 | scifort_hypsecant_ppf_vec_f64 |  | scifort_hypsecant_ppf_elementwise_f64 | hypsecant.ppf |
| scifort_hypsecant_probability_bridge | hypsecant_sf | scifort_hypsecant_sf_f64 | scifort_hypsecant_sf_vec_f64 |  | scifort_hypsecant_sf_elementwise_f64 | hypsecant.sf |
| scifort_integer_sequences_bridge | values_bernoulli |  |  | scifort_bernoulli_numbers_f64 |  | integer_sequences.bernoulli |
| scifort_integer_sequences_bridge | values_euler |  |  | scifort_euler_numbers_f64 |  | integer_sequences.euler |
| scifort_integer_sequences_bridge | values_stirling2 |  |  | scifort_stirling2_f64 |  | integer_sequences.stirling2 |
| scifort_integer_sequences_bridge | values_stirling2_array |  |  | scifort_stirling2_array_f64 |  | integer_sequences.stirling2_array |
| scifort_integrals_bridge | integrals_shichi |  |  | scifort_shichi_f64 |  | integrals.shichi |
| scifort_integrals_bridge | integrals_shichi_array |  |  | scifort_shichi_array_f64 |  | integrals.shichi_array |
| scifort_integrals_bridge | integrals_sici |  |  | scifort_sici_f64 |  | integrals.sici |
| scifort_integrals_bridge | integrals_sici_array |  |  | scifort_sici_array_f64 |  | integrals.sici_array |
| scifort_interpolate_aaa_bridge | cc |  |  | scifort_interpolate_aaa_cc |  | interpolate_aaa.cc |
| scifort_interpolate_aaa_bridge | cr |  |  | scifort_interpolate_aaa_cr |  | interpolate_aaa.cr |
| scifort_interpolate_aaa_bridge | rc |  |  | scifort_interpolate_aaa_rc |  | interpolate_aaa.rc |
| scifort_interpolate_aaa_bridge | rr |  |  | scifort_interpolate_aaa_rr |  | interpolate_aaa.rr |
| scifort_interpolate_aaa_complex_bridge | clean_up |  |  | scifort_interpolate_aaa_complex_clean_up |  | interpolate_aaa_complex.clean_up |
| scifort_interpolate_aaa_complex_bridge | cleanup_status |  |  | scifort_interpolate_aaa_complex_cleanup_status |  | interpolate_aaa_complex.cleanup_status |
| scifort_interpolate_aaa_complex_bridge | converged |  |  | scifort_interpolate_aaa_complex_converged |  | interpolate_aaa_complex.converged |
| scifort_interpolate_aaa_complex_bridge | errors |  |  | scifort_interpolate_aaa_complex_errors |  | interpolate_aaa_complex.errors |
| scifort_interpolate_aaa_complex_bridge | fit_status |  |  | scifort_interpolate_aaa_complex_fit_status |  | interpolate_aaa_complex.fit_status |
| scifort_interpolate_aaa_complex_bridge | max_error |  |  | scifort_interpolate_aaa_complex_max_error |  | interpolate_aaa_complex.max_error |
| scifort_interpolate_aaa_complex_bridge | poles |  |  | scifort_interpolate_aaa_complex_poles |  | interpolate_aaa_complex.poles |
| scifort_interpolate_aaa_complex_bridge | residues |  |  | scifort_interpolate_aaa_complex_residues |  | interpolate_aaa_complex.residues |
| scifort_interpolate_aaa_complex_bridge | roots |  |  | scifort_interpolate_aaa_complex_roots |  | interpolate_aaa_complex.roots |
| scifort_interpolate_aaa_complex_bridge | support_points |  |  | scifort_interpolate_aaa_complex_support_points |  | interpolate_aaa_complex.support_points |
| scifort_interpolate_aaa_complex_bridge | support_values |  |  | scifort_interpolate_aaa_complex_support_values |  | interpolate_aaa_complex.support_values |
| scifort_interpolate_aaa_complex_bridge | valid |  |  | scifort_interpolate_aaa_complex_valid |  | interpolate_aaa_complex.valid |
| scifort_interpolate_aaa_complex_bridge | value_complex |  |  | scifort_interpolate_aaa_complex_value_complex |  | interpolate_aaa_complex.value_complex |
| scifort_interpolate_aaa_complex_bridge | value_real |  |  | scifort_interpolate_aaa_complex_value_real |  | interpolate_aaa_complex.value_real |
| scifort_interpolate_aaa_complex_bridge | values_complex |  |  | scifort_interpolate_aaa_complex_values_complex |  | interpolate_aaa_complex.values_complex |
| scifort_interpolate_aaa_complex_bridge | values_real |  |  | scifort_interpolate_aaa_complex_values_real |  | interpolate_aaa_complex.values_real |
| scifort_interpolate_aaa_complex_bridge | weights |  |  | scifort_interpolate_aaa_complex_weights |  | interpolate_aaa_complex.weights |
| scifort_interpolate_aaa_real_bridge | clean_up |  |  | scifort_interpolate_aaa_real_clean_up |  | interpolate_aaa_real.clean_up |
| scifort_interpolate_aaa_real_bridge | cleanup_status |  |  | scifort_interpolate_aaa_real_cleanup_status |  | interpolate_aaa_real.cleanup_status |
| scifort_interpolate_aaa_real_bridge | converged |  |  | scifort_interpolate_aaa_real_converged |  | interpolate_aaa_real.converged |
| scifort_interpolate_aaa_real_bridge | errors |  |  | scifort_interpolate_aaa_real_errors |  | interpolate_aaa_real.errors |
| scifort_interpolate_aaa_real_bridge | fit_status |  |  | scifort_interpolate_aaa_real_fit_status |  | interpolate_aaa_real.fit_status |
| scifort_interpolate_aaa_real_bridge | max_error |  |  | scifort_interpolate_aaa_real_max_error |  | interpolate_aaa_real.max_error |
| scifort_interpolate_aaa_real_bridge | poles |  |  | scifort_interpolate_aaa_real_poles |  | interpolate_aaa_real.poles |
| scifort_interpolate_aaa_real_bridge | residues |  |  | scifort_interpolate_aaa_real_residues |  | interpolate_aaa_real.residues |
| scifort_interpolate_aaa_real_bridge | roots |  |  | scifort_interpolate_aaa_real_roots |  | interpolate_aaa_real.roots |
| scifort_interpolate_aaa_real_bridge | support_points |  |  | scifort_interpolate_aaa_real_support_points |  | interpolate_aaa_real.support_points |
| scifort_interpolate_aaa_real_bridge | support_values |  |  | scifort_interpolate_aaa_real_support_values |  | interpolate_aaa_real.support_values |
| scifort_interpolate_aaa_real_bridge | valid |  |  | scifort_interpolate_aaa_real_valid |  | interpolate_aaa_real.valid |
| scifort_interpolate_aaa_real_bridge | value_complex |  |  | scifort_interpolate_aaa_real_value_complex |  | interpolate_aaa_real.value_complex |
| scifort_interpolate_aaa_real_bridge | value_real |  |  | scifort_interpolate_aaa_real_value_real |  | interpolate_aaa_real.value_real |
| scifort_interpolate_aaa_real_bridge | values_complex |  |  | scifort_interpolate_aaa_real_values_complex |  | interpolate_aaa_real.values_complex |
| scifort_interpolate_aaa_real_bridge | values_real |  |  | scifort_interpolate_aaa_real_values_real |  | interpolate_aaa_real.values_real |
| scifort_interpolate_aaa_real_bridge | weights |  |  | scifort_interpolate_aaa_real_weights |  | interpolate_aaa_real.weights |
| scifort_interpolate_barycentric_bridge | barycentric_complex_matrix |  |  | scifort_interpolate_barycentric_barycentric_complex_matrix |  | interpolate_barycentric.barycentric_complex_matrix |
| scifort_interpolate_barycentric_bridge | barycentric_complex_vector |  |  | scifort_interpolate_barycentric_barycentric_complex_vector |  | interpolate_barycentric.barycentric_complex_vector |
| scifort_interpolate_barycentric_bridge | barycentric_interpolate_complex |  |  | scifort_interpolate_barycentric_barycentric_interpolate_complex |  | interpolate_barycentric.barycentric_interpolate_complex |
| scifort_interpolate_barycentric_bridge | barycentric_interpolate_real |  |  | scifort_interpolate_barycentric_barycentric_interpolate_real |  | interpolate_barycentric.barycentric_interpolate_real |
| scifort_interpolate_barycentric_bridge | barycentric_real_matrix |  |  | scifort_interpolate_barycentric_barycentric_real_matrix |  | interpolate_barycentric.barycentric_real_matrix |
| scifort_interpolate_barycentric_bridge | barycentric_real_vector |  |  | scifort_interpolate_barycentric_barycentric_real_vector |  | interpolate_barycentric.barycentric_real_vector |
| scifort_interpolate_barycentric_complex_bridge | add_nodes |  |  | scifort_interpolate_barycentric_complex_add_nodes |  | interpolate_barycentric_complex.add_nodes |
| scifort_interpolate_barycentric_complex_bridge | channels |  |  | scifort_interpolate_barycentric_complex_channels |  | interpolate_barycentric_complex.channels |
| scifort_interpolate_barycentric_complex_bridge | derivative |  |  | scifort_interpolate_barycentric_complex_derivative |  | interpolate_barycentric_complex.derivative |
| scifort_interpolate_barycentric_complex_bridge | evaluate |  |  | scifort_interpolate_barycentric_complex_evaluate |  | interpolate_barycentric_complex.evaluate |
| scifort_interpolate_barycentric_complex_bridge | nodes |  |  | scifort_interpolate_barycentric_complex_nodes |  | interpolate_barycentric_complex.nodes |
| scifort_interpolate_barycentric_complex_bridge | set_values |  |  | scifort_interpolate_barycentric_complex_set_values |  | interpolate_barycentric_complex.set_values |
| scifort_interpolate_barycentric_complex_bridge | valid |  |  | scifort_interpolate_barycentric_complex_valid |  | interpolate_barycentric_complex.valid |
| scifort_interpolate_barycentric_complex_bridge | value |  |  | scifort_interpolate_barycentric_complex_value |  | interpolate_barycentric_complex.value |
| scifort_interpolate_barycentric_complex_bridge | weights |  |  | scifort_interpolate_barycentric_complex_weights |  | interpolate_barycentric_complex.weights |
| scifort_interpolate_barycentric_real_bridge | add_nodes |  |  | scifort_interpolate_barycentric_real_add_nodes |  | interpolate_barycentric_real.add_nodes |
| scifort_interpolate_barycentric_real_bridge | channels |  |  | scifort_interpolate_barycentric_real_channels |  | interpolate_barycentric_real.channels |
| scifort_interpolate_barycentric_real_bridge | derivative |  |  | scifort_interpolate_barycentric_real_derivative |  | interpolate_barycentric_real.derivative |
| scifort_interpolate_barycentric_real_bridge | evaluate |  |  | scifort_interpolate_barycentric_real_evaluate |  | interpolate_barycentric_real.evaluate |
| scifort_interpolate_barycentric_real_bridge | nodes |  |  | scifort_interpolate_barycentric_real_nodes |  | interpolate_barycentric_real.nodes |
| scifort_interpolate_barycentric_real_bridge | set_values |  |  | scifort_interpolate_barycentric_real_set_values |  | interpolate_barycentric_real.set_values |
| scifort_interpolate_barycentric_real_bridge | valid |  |  | scifort_interpolate_barycentric_real_valid |  | interpolate_barycentric_real.valid |
| scifort_interpolate_barycentric_real_bridge | value |  |  | scifort_interpolate_barycentric_real_value |  | interpolate_barycentric_real.value |
| scifort_interpolate_barycentric_real_bridge | weights |  |  | scifort_interpolate_barycentric_real_weights |  | interpolate_barycentric_real.weights |
| scifort_interpolate_bpoly_complex_bridge | antiderivative |  |  | scifort_interpolate_bpoly_complex_antiderivative |  | interpolate_bpoly_complex.antiderivative |
| scifort_interpolate_bpoly_complex_bridge | channels |  |  | scifort_interpolate_bpoly_complex_channels |  | interpolate_bpoly_complex.channels |
| scifort_interpolate_bpoly_complex_bridge | coefficients |  |  | scifort_interpolate_bpoly_complex_coefficients |  | interpolate_bpoly_complex.coefficients |
| scifort_interpolate_bpoly_complex_bridge | derivative |  |  | scifort_interpolate_bpoly_complex_derivative |  | interpolate_bpoly_complex.derivative |
| scifort_interpolate_bpoly_complex_bridge | evaluate_array |  |  | scifort_interpolate_bpoly_complex_evaluate_array |  | interpolate_bpoly_complex.evaluate_array |
| scifort_interpolate_bpoly_complex_bridge | evaluate_scalar |  |  | scifort_interpolate_bpoly_complex_evaluate_scalar |  | interpolate_bpoly_complex.evaluate_scalar |
| scifort_interpolate_bpoly_complex_bridge | extend_channels |  |  | scifort_interpolate_bpoly_complex_extend_channels |  | interpolate_bpoly_complex.extend_channels |
| scifort_interpolate_bpoly_complex_bridge | extend_scalar |  |  | scifort_interpolate_bpoly_complex_extend_scalar |  | interpolate_bpoly_complex.extend_scalar |
| scifort_interpolate_bpoly_complex_bridge | from_channel |  |  | scifort_interpolate_bpoly_complex_from_channel |  | interpolate_bpoly_complex.from_channel |
| scifort_interpolate_bpoly_complex_bridge | from_other_basis |  |  | scifort_interpolate_bpoly_complex_from_other_basis |  | interpolate_bpoly_complex.from_other_basis |
| scifort_interpolate_bpoly_complex_bridge | from_scalar |  |  | scifort_interpolate_bpoly_complex_from_scalar |  | interpolate_bpoly_complex.from_scalar |
| scifort_interpolate_bpoly_complex_bridge | integral |  |  | scifort_interpolate_bpoly_complex_integral |  | interpolate_bpoly_complex.integral |
| scifort_interpolate_bpoly_complex_bridge | integrate |  |  | scifort_interpolate_bpoly_complex_integrate |  | interpolate_bpoly_complex.integrate |
| scifort_interpolate_bpoly_complex_bridge | knots |  |  | scifort_interpolate_bpoly_complex_knots |  | interpolate_bpoly_complex.knots |
| scifort_interpolate_bpoly_complex_bridge | valid |  |  | scifort_interpolate_bpoly_complex_valid |  | interpolate_bpoly_complex.valid |
| scifort_interpolate_bpoly_complex_bridge | value |  |  | scifort_interpolate_bpoly_complex_value |  | interpolate_bpoly_complex.value |
| scifort_interpolate_bpoly_complex_bridge | values_single_channel |  |  | scifort_interpolate_bpoly_complex_values_single_channel |  | interpolate_bpoly_complex.values_single_channel |
| scifort_interpolate_bpoly_real_bridge | antiderivative |  |  | scifort_interpolate_bpoly_real_antiderivative |  | interpolate_bpoly_real.antiderivative |
| scifort_interpolate_bpoly_real_bridge | channels |  |  | scifort_interpolate_bpoly_real_channels |  | interpolate_bpoly_real.channels |
| scifort_interpolate_bpoly_real_bridge | coefficients |  |  | scifort_interpolate_bpoly_real_coefficients |  | interpolate_bpoly_real.coefficients |
| scifort_interpolate_bpoly_real_bridge | derivative |  |  | scifort_interpolate_bpoly_real_derivative |  | interpolate_bpoly_real.derivative |
| scifort_interpolate_bpoly_real_bridge | evaluate_array |  |  | scifort_interpolate_bpoly_real_evaluate_array |  | interpolate_bpoly_real.evaluate_array |
| scifort_interpolate_bpoly_real_bridge | evaluate_scalar |  |  | scifort_interpolate_bpoly_real_evaluate_scalar |  | interpolate_bpoly_real.evaluate_scalar |
| scifort_interpolate_bpoly_real_bridge | extend_channels |  |  | scifort_interpolate_bpoly_real_extend_channels |  | interpolate_bpoly_real.extend_channels |
| scifort_interpolate_bpoly_real_bridge | extend_scalar |  |  | scifort_interpolate_bpoly_real_extend_scalar |  | interpolate_bpoly_real.extend_scalar |
| scifort_interpolate_bpoly_real_bridge | from_channel |  |  | scifort_interpolate_bpoly_real_from_channel |  | interpolate_bpoly_real.from_channel |
| scifort_interpolate_bpoly_real_bridge | from_derivatives_channels |  |  | scifort_interpolate_bpoly_real_from_derivatives_channels |  | interpolate_bpoly_real.from_derivatives_channels |
| scifort_interpolate_bpoly_real_bridge | from_derivatives_scalar |  |  | scifort_interpolate_bpoly_real_from_derivatives_scalar |  | interpolate_bpoly_real.from_derivatives_scalar |
| scifort_interpolate_bpoly_real_bridge | from_other_basis |  |  | scifort_interpolate_bpoly_real_from_other_basis |  | interpolate_bpoly_real.from_other_basis |
| scifort_interpolate_bpoly_real_bridge | from_scalar |  |  | scifort_interpolate_bpoly_real_from_scalar |  | interpolate_bpoly_real.from_scalar |
| scifort_interpolate_bpoly_real_bridge | integral |  |  | scifort_interpolate_bpoly_real_integral |  | interpolate_bpoly_real.integral |
| scifort_interpolate_bpoly_real_bridge | integrate |  |  | scifort_interpolate_bpoly_real_integrate |  | interpolate_bpoly_real.integrate |
| scifort_interpolate_bpoly_real_bridge | knots |  |  | scifort_interpolate_bpoly_real_knots |  | interpolate_bpoly_real.knots |
| scifort_interpolate_bpoly_real_bridge | valid |  |  | scifort_interpolate_bpoly_real_valid |  | interpolate_bpoly_real.valid |
| scifort_interpolate_bpoly_real_bridge | value |  |  | scifort_interpolate_bpoly_real_value |  | interpolate_bpoly_real.value |
| scifort_interpolate_bpoly_real_bridge | values_single_channel |  |  | scifort_interpolate_bpoly_real_values_single_channel |  | interpolate_bpoly_real.values_single_channel |
| scifort_interpolate_bspline_bridge | design_matrix |  |  | scifort_interpolate_bspline_design_matrix |  | interpolate_bspline.design_matrix |
| scifort_interpolate_bspline_bridge | from_coefficients_channels |  |  | scifort_interpolate_bspline_from_coefficients_channels |  | interpolate_bspline.from_coefficients_channels |
| scifort_interpolate_bspline_bridge | from_coefficients_scalar |  |  | scifort_interpolate_bspline_from_coefficients_scalar |  | interpolate_bspline.from_coefficients_scalar |
| scifort_interpolate_bspline_bridge | interpolated_channels |  |  | scifort_interpolate_bspline_interpolated_channels |  | interpolate_bspline.interpolated_channels |
| scifort_interpolate_bspline_bridge | interpolated_scalar |  |  | scifort_interpolate_bspline_interpolated_scalar |  | interpolate_bspline.interpolated_scalar |
| scifort_interpolate_bspline_bridge | lsq_univariate_spline_channels |  |  | scifort_interpolate_bspline_lsq_univariate_spline_channels |  | interpolate_bspline.lsq_univariate_spline_channels |
| scifort_interpolate_bspline_bridge | lsq_univariate_spline_scalar |  |  | scifort_interpolate_bspline_lsq_univariate_spline_scalar |  | interpolate_bspline.lsq_univariate_spline_scalar |
| scifort_interpolate_bspline_bridge | make_interp_spline_channels |  |  | scifort_interpolate_bspline_make_interp_spline_channels |  | interpolate_bspline.make_interp_spline_channels |
| scifort_interpolate_bspline_bridge | make_interp_spline_scalar |  |  | scifort_interpolate_bspline_make_interp_spline_scalar |  | interpolate_bspline.make_interp_spline_scalar |
| scifort_interpolate_bspline_bridge | make_lsq_spline_channels |  |  | scifort_interpolate_bspline_make_lsq_spline_channels |  | interpolate_bspline.make_lsq_spline_channels |
| scifort_interpolate_bspline_bridge | make_lsq_spline_scalar |  |  | scifort_interpolate_bspline_make_lsq_spline_scalar |  | interpolate_bspline.make_lsq_spline_scalar |
| scifort_interpolate_bspline_channels_bridge | channels |  |  | scifort_interpolate_bspline_channels_channels |  | interpolate_bspline_channels.channels |
| scifort_interpolate_bspline_channels_bridge | coefficients |  |  | scifort_interpolate_bspline_channels_coefficients |  | interpolate_bspline_channels.coefficients |
| scifort_interpolate_bspline_channels_bridge | derivative_values_scalar |  |  | scifort_interpolate_bspline_channels_derivative_values_scalar |  | interpolate_bspline_channels.derivative_values_scalar |
| scifort_interpolate_bspline_channels_bridge | derivative_values_vector |  |  | scifort_interpolate_bspline_channels_derivative_values_vector |  | interpolate_bspline_channels.derivative_values_vector |
| scifort_interpolate_bspline_channels_bridge | evaluate_scalar |  |  | scifort_interpolate_bspline_channels_evaluate_scalar |  | interpolate_bspline_channels.evaluate_scalar |
| scifort_interpolate_bspline_channels_bridge | evaluate_vector |  |  | scifort_interpolate_bspline_channels_evaluate_vector |  | interpolate_bspline_channels.evaluate_vector |
| scifort_interpolate_bspline_channels_bridge | insert_knot |  |  | scifort_interpolate_bspline_channels_insert_knot |  | interpolate_bspline_channels.insert_knot |
| scifort_interpolate_bspline_channels_bridge | integrate |  |  | scifort_interpolate_bspline_channels_integrate |  | interpolate_bspline_channels.integrate |
| scifort_interpolate_bspline_channels_bridge | knots |  |  | scifort_interpolate_bspline_channels_knots |  | interpolate_bspline_channels.knots |
| scifort_interpolate_bspline_channels_bridge | valid |  |  | scifort_interpolate_bspline_channels_valid |  | interpolate_bspline_channels.valid |
| scifort_interpolate_bspline_conversion_bridge | ppoly_from_channels |  |  | scifort_interpolate_bspline_conversion_ppoly_from_channels |  | interpolate_bspline_conversion.ppoly_from_channels |
| scifort_interpolate_bspline_conversion_bridge | ppoly_from_scalar |  |  | scifort_interpolate_bspline_conversion_ppoly_from_scalar |  | interpolate_bspline_conversion.ppoly_from_scalar |
| scifort_interpolate_bspline_scalar_bridge | antiderivative |  |  | scifort_interpolate_bspline_scalar_antiderivative |  | interpolate_bspline_scalar.antiderivative |
| scifort_interpolate_bspline_scalar_bridge | coefficients |  |  | scifort_interpolate_bspline_scalar_coefficients |  | interpolate_bspline_scalar.coefficients |
| scifort_interpolate_bspline_scalar_bridge | degree |  |  | scifort_interpolate_bspline_scalar_degree |  | interpolate_bspline_scalar.degree |
| scifort_interpolate_bspline_scalar_bridge | derivative_spline |  |  | scifort_interpolate_bspline_scalar_derivative_spline |  | interpolate_bspline_scalar.derivative_spline |
| scifort_interpolate_bspline_scalar_bridge | derivative_values_scalar |  |  | scifort_interpolate_bspline_scalar_derivative_values_scalar |  | interpolate_bspline_scalar.derivative_values_scalar |
| scifort_interpolate_bspline_scalar_bridge | derivative_values_vector |  |  | scifort_interpolate_bspline_scalar_derivative_values_vector |  | interpolate_bspline_scalar.derivative_values_vector |
| scifort_interpolate_bspline_scalar_bridge | evaluate_scalar |  |  | scifort_interpolate_bspline_scalar_evaluate_scalar |  | interpolate_bspline_scalar.evaluate_scalar |
| scifort_interpolate_bspline_scalar_bridge | evaluate_vector |  |  | scifort_interpolate_bspline_scalar_evaluate_vector |  | interpolate_bspline_scalar.evaluate_vector |
| scifort_interpolate_bspline_scalar_bridge | insert_knot |  |  | scifort_interpolate_bspline_scalar_insert_knot |  | interpolate_bspline_scalar.insert_knot |
| scifort_interpolate_bspline_scalar_bridge | integrate |  |  | scifort_interpolate_bspline_scalar_integrate |  | interpolate_bspline_scalar.integrate |
| scifort_interpolate_bspline_scalar_bridge | knots |  |  | scifort_interpolate_bspline_scalar_knots |  | interpolate_bspline_scalar.knots |
| scifort_interpolate_bspline_scalar_bridge | valid |  |  | scifort_interpolate_bspline_scalar_valid |  | interpolate_bspline_scalar.valid |
| scifort_interpolate_clough_complex_bridge | converged |  |  | scifort_interpolate_clough_complex_converged |  | interpolate_clough_complex.converged |
| scifort_interpolate_clough_complex_bridge | evaluate_many |  |  | scifort_interpolate_clough_complex_evaluate_many |  | interpolate_clough_complex.evaluate_many |
| scifort_interpolate_clough_complex_bridge | evaluate_one |  |  | scifort_interpolate_clough_complex_evaluate_one |  | interpolate_clough_complex.evaluate_one |
| scifort_interpolate_clough_complex_bridge | from_matrix |  |  | scifort_interpolate_clough_complex_from_matrix |  | interpolate_clough_complex.from_matrix |
| scifort_interpolate_clough_complex_bridge | from_vector |  |  | scifort_interpolate_clough_complex_from_vector |  | interpolate_clough_complex.from_vector |
| scifort_interpolate_clough_complex_bridge | get_channels |  |  | scifort_interpolate_clough_complex_get_channels |  | interpolate_clough_complex.get_channels |
| scifort_interpolate_clough_complex_bridge | simplices |  |  | scifort_interpolate_clough_complex_simplices |  | interpolate_clough_complex.simplices |
| scifort_interpolate_clough_complex_bridge | valid |  |  | scifort_interpolate_clough_complex_valid |  | interpolate_clough_complex.valid |
| scifort_interpolate_clough_complex_bridge | value |  |  | scifort_interpolate_clough_complex_value |  | interpolate_clough_complex.value |
| scifort_interpolate_clough_real_bridge | converged |  |  | scifort_interpolate_clough_real_converged |  | interpolate_clough_real.converged |
| scifort_interpolate_clough_real_bridge | evaluate_many |  |  | scifort_interpolate_clough_real_evaluate_many |  | interpolate_clough_real.evaluate_many |
| scifort_interpolate_clough_real_bridge | evaluate_one |  |  | scifort_interpolate_clough_real_evaluate_one |  | interpolate_clough_real.evaluate_one |
| scifort_interpolate_clough_real_bridge | from_matrix |  |  | scifort_interpolate_clough_real_from_matrix |  | interpolate_clough_real.from_matrix |
| scifort_interpolate_clough_real_bridge | from_vector |  |  | scifort_interpolate_clough_real_from_vector |  | interpolate_clough_real.from_vector |
| scifort_interpolate_clough_real_bridge | get_channels |  |  | scifort_interpolate_clough_real_get_channels |  | interpolate_clough_real.get_channels |
| scifort_interpolate_clough_real_bridge | simplices |  |  | scifort_interpolate_clough_real_simplices |  | interpolate_clough_real.simplices |
| scifort_interpolate_clough_real_bridge | valid |  |  | scifort_interpolate_clough_real_valid |  | interpolate_clough_real.valid |
| scifort_interpolate_clough_real_bridge | value |  |  | scifort_interpolate_clough_real_value |  | interpolate_clough_real.value |
| scifort_interpolate_cubic_bridge | akima |  |  | scifort_interpolate_cubic_akima |  | interpolate_cubic.akima |
| scifort_interpolate_cubic_bridge | hermite |  |  | scifort_interpolate_cubic_hermite |  | interpolate_cubic.hermite |
| scifort_interpolate_cubic_bridge | pchip |  |  | scifort_interpolate_cubic_pchip |  | interpolate_cubic.pchip |
| scifort_interpolate_cubic_bridge | pchip_interpolate_array |  |  | scifort_interpolate_cubic_pchip_interpolate_array |  | interpolate_cubic.pchip_interpolate_array |
| scifort_interpolate_cubic_bridge | pchip_interpolate_scalar |  |  | scifort_interpolate_cubic_pchip_interpolate_scalar |  | interpolate_cubic.pchip_interpolate_scalar |
| scifort_interpolate_cubic_bridge | ppoly_from_cubic_channels |  |  | scifort_interpolate_cubic_ppoly_from_cubic_channels |  | interpolate_cubic.ppoly_from_cubic_channels |
| scifort_interpolate_cubic_bridge | ppoly_from_cubic_scalar |  |  | scifort_interpolate_cubic_ppoly_from_cubic_scalar |  | interpolate_cubic.ppoly_from_cubic_scalar |
| scifort_interpolate_cubic_bridge | spline_channels |  |  | scifort_interpolate_cubic_spline_channels |  | interpolate_cubic.spline_channels |
| scifort_interpolate_cubic_bridge | spline_scalar |  |  | scifort_interpolate_cubic_spline_scalar |  | interpolate_cubic.spline_scalar |
| scifort_interpolate_cubic_channels_bridge | coefficients |  |  | scifort_interpolate_cubic_channels_coefficients |  | interpolate_cubic_channels.coefficients |
| scifort_interpolate_cubic_channels_bridge | derivative_array |  |  | scifort_interpolate_cubic_channels_derivative_array |  | interpolate_cubic_channels.derivative_array |
| scifort_interpolate_cubic_channels_bridge | derivative_scalar |  |  | scifort_interpolate_cubic_channels_derivative_scalar |  | interpolate_cubic_channels.derivative_scalar |
| scifort_interpolate_cubic_channels_bridge | evaluate_array |  |  | scifort_interpolate_cubic_channels_evaluate_array |  | interpolate_cubic_channels.evaluate_array |
| scifort_interpolate_cubic_channels_bridge | evaluate_scalar |  |  | scifort_interpolate_cubic_channels_evaluate_scalar |  | interpolate_cubic_channels.evaluate_scalar |
| scifort_interpolate_cubic_channels_bridge | integrate |  |  | scifort_interpolate_cubic_channels_integrate |  | interpolate_cubic_channels.integrate |
| scifort_interpolate_cubic_channels_bridge | valid |  |  | scifort_interpolate_cubic_channels_valid |  | interpolate_cubic_channels.valid |
| scifort_interpolate_cubic_scalar_bridge | coefficients |  |  | scifort_interpolate_cubic_scalar_coefficients |  | interpolate_cubic_scalar.coefficients |
| scifort_interpolate_cubic_scalar_bridge | derivative_array |  |  | scifort_interpolate_cubic_scalar_derivative_array |  | interpolate_cubic_scalar.derivative_array |
| scifort_interpolate_cubic_scalar_bridge | derivative_scalar |  |  | scifort_interpolate_cubic_scalar_derivative_scalar |  | interpolate_cubic_scalar.derivative_scalar |
| scifort_interpolate_cubic_scalar_bridge | evaluate_array |  |  | scifort_interpolate_cubic_scalar_evaluate_array |  | interpolate_cubic_scalar.evaluate_array |
| scifort_interpolate_cubic_scalar_bridge | evaluate_scalar |  |  | scifort_interpolate_cubic_scalar_evaluate_scalar |  | interpolate_cubic_scalar.evaluate_scalar |
| scifort_interpolate_cubic_scalar_bridge | integrate |  |  | scifort_interpolate_cubic_scalar_integrate |  | interpolate_cubic_scalar.integrate |
| scifort_interpolate_cubic_scalar_bridge | knots |  |  | scifort_interpolate_cubic_scalar_knots |  | interpolate_cubic_scalar.knots |
| scifort_interpolate_cubic_scalar_bridge | valid |  |  | scifort_interpolate_cubic_scalar_valid |  | interpolate_cubic_scalar.valid |
| scifort_interpolate_delaunay_bridge | delaunay_2d |  |  | scifort_interpolate_delaunay_delaunay_2d |  | interpolate_delaunay.delaunay_2d |
| scifort_interpolate_delaunay_bridge | delaunay_3d |  |  | scifort_interpolate_delaunay_delaunay_3d |  | interpolate_delaunay.delaunay_3d |
| scifort_interpolate_delaunay_bridge | delaunay_nd |  |  | scifort_interpolate_delaunay_delaunay_nd |  | interpolate_delaunay.delaunay_nd |
| scifort_interpolate_fitpack_bridge | make_splprep |  |  | scifort_interpolate_fitpack_make_splprep |  | interpolate_fitpack.make_splprep |
| scifort_interpolate_fitpack_bridge | make_splrep |  |  | scifort_interpolate_fitpack_make_splrep |  | interpolate_fitpack.make_splrep |
| scifort_interpolate_fitpack_bridge | splprep_stateful |  |  | scifort_interpolate_fitpack_splprep_stateful |  | interpolate_fitpack.splprep_stateful |
| scifort_interpolate_fitpack_bridge | splprep_stateless |  |  | scifort_interpolate_fitpack_splprep_stateless |  | interpolate_fitpack.splprep_stateless |
| scifort_interpolate_fitpack_bridge | splrep_stateful |  |  | scifort_interpolate_fitpack_splrep_stateful |  | interpolate_fitpack.splrep_stateful |
| scifort_interpolate_fitpack_bridge | splrep_stateless |  |  | scifort_interpolate_fitpack_splrep_stateless |  | interpolate_fitpack.splrep_stateless |
| scifort_interpolate_floater_complex_bridge | channels |  |  | scifort_interpolate_floater_complex_channels |  | interpolate_floater_complex.channels |
| scifort_interpolate_floater_complex_bridge | degree |  |  | scifort_interpolate_floater_complex_degree |  | interpolate_floater_complex.degree |
| scifort_interpolate_floater_complex_bridge | evaluate |  |  | scifort_interpolate_floater_complex_evaluate |  | interpolate_floater_complex.evaluate |
| scifort_interpolate_floater_complex_bridge | nodes |  |  | scifort_interpolate_floater_complex_nodes |  | interpolate_floater_complex.nodes |
| scifort_interpolate_floater_complex_bridge | valid |  |  | scifort_interpolate_floater_complex_valid |  | interpolate_floater_complex.valid |
| scifort_interpolate_floater_complex_bridge | value |  |  | scifort_interpolate_floater_complex_value |  | interpolate_floater_complex.value |
| scifort_interpolate_floater_complex_bridge | weights |  |  | scifort_interpolate_floater_complex_weights |  | interpolate_floater_complex.weights |
| scifort_interpolate_floater_real_bridge | channels |  |  | scifort_interpolate_floater_real_channels |  | interpolate_floater_real.channels |
| scifort_interpolate_floater_real_bridge | degree |  |  | scifort_interpolate_floater_real_degree |  | interpolate_floater_real.degree |
| scifort_interpolate_floater_real_bridge | evaluate |  |  | scifort_interpolate_floater_real_evaluate |  | interpolate_floater_real.evaluate |
| scifort_interpolate_floater_real_bridge | nodes |  |  | scifort_interpolate_floater_real_nodes |  | interpolate_floater_real.nodes |
| scifort_interpolate_floater_real_bridge | valid |  |  | scifort_interpolate_floater_real_valid |  | interpolate_floater_real.valid |
| scifort_interpolate_floater_real_bridge | value |  |  | scifort_interpolate_floater_real_value |  | interpolate_floater_real.value |
| scifort_interpolate_floater_real_bridge | weights |  |  | scifort_interpolate_floater_real_weights |  | interpolate_floater_real.weights |
| scifort_interpolate_global_bridge | floater_complex_matrix |  |  | scifort_interpolate_global_floater_complex_matrix |  | interpolate_global.floater_complex_matrix |
| scifort_interpolate_global_bridge | floater_complex_vector |  |  | scifort_interpolate_global_floater_complex_vector |  | interpolate_global.floater_complex_vector |
| scifort_interpolate_global_bridge | floater_real_matrix |  |  | scifort_interpolate_global_floater_real_matrix |  | interpolate_global.floater_real_matrix |
| scifort_interpolate_global_bridge | floater_real_vector |  |  | scifort_interpolate_global_floater_real_vector |  | interpolate_global.floater_real_vector |
| scifort_interpolate_global_bridge | krogh_complex_matrix |  |  | scifort_interpolate_global_krogh_complex_matrix |  | interpolate_global.krogh_complex_matrix |
| scifort_interpolate_global_bridge | krogh_complex_vector |  |  | scifort_interpolate_global_krogh_complex_vector |  | interpolate_global.krogh_complex_vector |
| scifort_interpolate_global_bridge | krogh_interpolate_complex |  |  | scifort_interpolate_global_krogh_interpolate_complex |  | interpolate_global.krogh_interpolate_complex |
| scifort_interpolate_global_bridge | krogh_interpolate_real |  |  | scifort_interpolate_global_krogh_interpolate_real |  | interpolate_global.krogh_interpolate_real |
| scifort_interpolate_global_bridge | krogh_real_matrix |  |  | scifort_interpolate_global_krogh_real_matrix |  | interpolate_global.krogh_real_matrix |
| scifort_interpolate_global_bridge | krogh_real_vector |  |  | scifort_interpolate_global_krogh_real_vector |  | interpolate_global.krogh_real_vector |
| scifort_interpolate_global_ownership | barycentric_complex_create |  |  | scifort_interpolate_barycentric_complex_create |  | interpolate_global_ownership.barycentric_complex_create |
| scifort_interpolate_global_ownership | barycentric_complex_destroy |  |  | scifort_interpolate_barycentric_complex_destroy |  | interpolate_global_ownership.barycentric_complex_destroy |
| scifort_interpolate_global_ownership | barycentric_real_create |  |  | scifort_interpolate_barycentric_real_create |  | interpolate_global_ownership.barycentric_real_create |
| scifort_interpolate_global_ownership | barycentric_real_destroy |  |  | scifort_interpolate_barycentric_real_destroy |  | interpolate_global_ownership.barycentric_real_destroy |
| scifort_interpolate_global_ownership | fb_owned_box_barycentric_complex |  |  |  |  |  |
| scifort_interpolate_global_ownership | fb_owned_box_barycentric_real |  |  |  |  |  |
| scifort_interpolate_global_ownership | fb_owned_box_floater_complex |  |  |  |  |  |
| scifort_interpolate_global_ownership | fb_owned_box_floater_real |  |  |  |  |  |
| scifort_interpolate_global_ownership | fb_owned_box_krogh_complex |  |  |  |  |  |
| scifort_interpolate_global_ownership | fb_owned_box_krogh_real |  |  |  |  |  |
| scifort_interpolate_global_ownership | fb_owned_type_barycentric_complex |  |  |  |  |  |
| scifort_interpolate_global_ownership | fb_owned_type_barycentric_real |  |  |  |  |  |
| scifort_interpolate_global_ownership | fb_owned_type_floater_complex |  |  |  |  |  |
| scifort_interpolate_global_ownership | fb_owned_type_floater_real |  |  |  |  |  |
| scifort_interpolate_global_ownership | fb_owned_type_krogh_complex |  |  |  |  |  |
| scifort_interpolate_global_ownership | fb_owned_type_krogh_real |  |  |  |  |  |
| scifort_interpolate_global_ownership | floater_complex_create |  |  | scifort_interpolate_floater_complex_create |  | interpolate_global_ownership.floater_complex_create |
| scifort_interpolate_global_ownership | floater_complex_destroy |  |  | scifort_interpolate_floater_complex_destroy |  | interpolate_global_ownership.floater_complex_destroy |
| scifort_interpolate_global_ownership | floater_real_create |  |  | scifort_interpolate_floater_real_create |  | interpolate_global_ownership.floater_real_create |
| scifort_interpolate_global_ownership | floater_real_destroy |  |  | scifort_interpolate_floater_real_destroy |  | interpolate_global_ownership.floater_real_destroy |
| scifort_interpolate_global_ownership | krogh_complex_create |  |  | scifort_interpolate_krogh_complex_create |  | interpolate_global_ownership.krogh_complex_create |
| scifort_interpolate_global_ownership | krogh_complex_destroy |  |  | scifort_interpolate_krogh_complex_destroy |  | interpolate_global_ownership.krogh_complex_destroy |
| scifort_interpolate_global_ownership | krogh_real_create |  |  | scifort_interpolate_krogh_real_create |  | interpolate_global_ownership.krogh_real_create |
| scifort_interpolate_global_ownership | krogh_real_destroy |  |  | scifort_interpolate_krogh_real_destroy |  | interpolate_global_ownership.krogh_real_destroy |
| scifort_interpolate_grid_axis_bridge | from_values |  |  | scifort_interpolate_grid_axis_from_values |  | interpolate_grid_axis.from_values |
| scifort_interpolate_grid_axis_bridge | points |  |  | scifort_interpolate_grid_axis_points |  | interpolate_grid_axis.points |
| scifort_interpolate_griddata_bridge | complex_matrix |  |  | scifort_interpolate_griddata_complex_matrix |  | interpolate_griddata.complex_matrix |
| scifort_interpolate_griddata_bridge | complex_vector |  |  | scifort_interpolate_griddata_complex_vector |  | interpolate_griddata.complex_vector |
| scifort_interpolate_griddata_bridge | real_matrix |  |  | scifort_interpolate_griddata_real_matrix |  | interpolate_griddata.real_matrix |
| scifort_interpolate_griddata_bridge | real_vector |  |  | scifort_interpolate_griddata_real_vector |  | interpolate_griddata.real_vector |
| scifort_interpolate_griddata_cubic_bridge | complex_matrix |  |  | scifort_interpolate_griddata_cubic_complex_matrix |  | interpolate_griddata_cubic.complex_matrix |
| scifort_interpolate_griddata_cubic_bridge | complex_vector |  |  | scifort_interpolate_griddata_cubic_complex_vector |  | interpolate_griddata_cubic.complex_vector |
| scifort_interpolate_griddata_cubic_bridge | real_matrix |  |  | scifort_interpolate_griddata_cubic_real_matrix |  | interpolate_griddata_cubic.real_matrix |
| scifort_interpolate_griddata_cubic_bridge | real_vector |  |  | scifort_interpolate_griddata_cubic_real_vector |  | interpolate_griddata_cubic.real_vector |
| scifort_interpolate_interpn_bridge | complex |  |  | scifort_interpolate_interpn_complex |  | interpolate_interpn.complex |
| scifort_interpolate_interpn_bridge | real |  |  | scifort_interpolate_interpn_real |  | interpolate_interpn.real |
| scifort_interpolate_krogh_complex_bridge | channels |  |  | scifort_interpolate_krogh_complex_channels |  | interpolate_krogh_complex.channels |
| scifort_interpolate_krogh_complex_bridge | derivative |  |  | scifort_interpolate_krogh_complex_derivative |  | interpolate_krogh_complex.derivative |
| scifort_interpolate_krogh_complex_bridge | derivatives |  |  | scifort_interpolate_krogh_complex_derivatives |  | interpolate_krogh_complex.derivatives |
| scifort_interpolate_krogh_complex_bridge | evaluate |  |  | scifort_interpolate_krogh_complex_evaluate |  | interpolate_krogh_complex.evaluate |
| scifort_interpolate_krogh_complex_bridge | nodes |  |  | scifort_interpolate_krogh_complex_nodes |  | interpolate_krogh_complex.nodes |
| scifort_interpolate_krogh_complex_bridge | valid |  |  | scifort_interpolate_krogh_complex_valid |  | interpolate_krogh_complex.valid |
| scifort_interpolate_krogh_complex_bridge | value |  |  | scifort_interpolate_krogh_complex_value |  | interpolate_krogh_complex.value |
| scifort_interpolate_krogh_real_bridge | channels |  |  | scifort_interpolate_krogh_real_channels |  | interpolate_krogh_real.channels |
| scifort_interpolate_krogh_real_bridge | derivative |  |  | scifort_interpolate_krogh_real_derivative |  | interpolate_krogh_real.derivative |
| scifort_interpolate_krogh_real_bridge | derivatives |  |  | scifort_interpolate_krogh_real_derivatives |  | interpolate_krogh_real.derivatives |
| scifort_interpolate_krogh_real_bridge | evaluate |  |  | scifort_interpolate_krogh_real_evaluate |  | interpolate_krogh_real.evaluate |
| scifort_interpolate_krogh_real_bridge | nodes |  |  | scifort_interpolate_krogh_real_nodes |  | interpolate_krogh_real.nodes |
| scifort_interpolate_krogh_real_bridge | valid |  |  | scifort_interpolate_krogh_real_valid |  | interpolate_krogh_real.valid |
| scifort_interpolate_krogh_real_bridge | value |  |  | scifort_interpolate_krogh_real_value |  | interpolate_krogh_real.value |
| scifort_interpolate_legacy_bridge | from_complex_matrix |  |  | scifort_interpolate_legacy_from_complex_matrix |  | interpolate_legacy.from_complex_matrix |
| scifort_interpolate_legacy_bridge | from_complex_vector |  |  | scifort_interpolate_legacy_from_complex_vector |  | interpolate_legacy.from_complex_vector |
| scifort_interpolate_legacy_bridge | from_real_matrix |  |  | scifort_interpolate_legacy_from_real_matrix |  | interpolate_legacy.from_real_matrix |
| scifort_interpolate_legacy_bridge | from_real_vector |  |  | scifort_interpolate_legacy_from_real_vector |  | interpolate_legacy.from_real_vector |
| scifort_interpolate_legacy_complex_bridge | channels |  |  | scifort_interpolate_legacy_complex_channels |  | interpolate_legacy_complex.channels |
| scifort_interpolate_legacy_complex_bridge | evaluate_many |  |  | scifort_interpolate_legacy_complex_evaluate_many |  | interpolate_legacy_complex.evaluate_many |
| scifort_interpolate_legacy_complex_bridge | evaluate_one |  |  | scifort_interpolate_legacy_complex_evaluate_one |  | interpolate_legacy_complex.evaluate_one |
| scifort_interpolate_legacy_complex_bridge | valid |  |  | scifort_interpolate_legacy_complex_valid |  | interpolate_legacy_complex.valid |
| scifort_interpolate_legacy_complex_bridge | value |  |  | scifort_interpolate_legacy_complex_value |  | interpolate_legacy_complex.value |
| scifort_interpolate_legacy_real_bridge | channels |  |  | scifort_interpolate_legacy_real_channels |  | interpolate_legacy_real.channels |
| scifort_interpolate_legacy_real_bridge | evaluate_many |  |  | scifort_interpolate_legacy_real_evaluate_many |  | interpolate_legacy_real.evaluate_many |
| scifort_interpolate_legacy_real_bridge | evaluate_one |  |  | scifort_interpolate_legacy_real_evaluate_one |  | interpolate_legacy_real.evaluate_one |
| scifort_interpolate_legacy_real_bridge | valid |  |  | scifort_interpolate_legacy_real_valid |  | interpolate_legacy_real.valid |
| scifort_interpolate_legacy_real_bridge | value |  |  | scifort_interpolate_legacy_real_value |  | interpolate_legacy_real.value |
| scifort_interpolate_linear_complex_bridge | evaluate_many |  |  | scifort_interpolate_linear_complex_evaluate_many |  | interpolate_linear_complex.evaluate_many |
| scifort_interpolate_linear_complex_bridge | evaluate_one |  |  | scifort_interpolate_linear_complex_evaluate_one |  | interpolate_linear_complex.evaluate_one |
| scifort_interpolate_linear_complex_bridge | from_matrix |  |  | scifort_interpolate_linear_complex_from_matrix |  | interpolate_linear_complex.from_matrix |
| scifort_interpolate_linear_complex_bridge | from_vector |  |  | scifort_interpolate_linear_complex_from_vector |  | interpolate_linear_complex.from_vector |
| scifort_interpolate_linear_complex_bridge | get_channels |  |  | scifort_interpolate_linear_complex_get_channels |  | interpolate_linear_complex.get_channels |
| scifort_interpolate_linear_complex_bridge | get_dimensions |  |  | scifort_interpolate_linear_complex_get_dimensions |  | interpolate_linear_complex.get_dimensions |
| scifort_interpolate_linear_complex_bridge | simplices |  |  | scifort_interpolate_linear_complex_simplices |  | interpolate_linear_complex.simplices |
| scifort_interpolate_linear_complex_bridge | valid |  |  | scifort_interpolate_linear_complex_valid |  | interpolate_linear_complex.valid |
| scifort_interpolate_linear_complex_bridge | value |  |  | scifort_interpolate_linear_complex_value |  | interpolate_linear_complex.value |
| scifort_interpolate_linear_real_bridge | evaluate_many |  |  | scifort_interpolate_linear_real_evaluate_many |  | interpolate_linear_real.evaluate_many |
| scifort_interpolate_linear_real_bridge | evaluate_one |  |  | scifort_interpolate_linear_real_evaluate_one |  | interpolate_linear_real.evaluate_one |
| scifort_interpolate_linear_real_bridge | from_matrix |  |  | scifort_interpolate_linear_real_from_matrix |  | interpolate_linear_real.from_matrix |
| scifort_interpolate_linear_real_bridge | from_vector |  |  | scifort_interpolate_linear_real_from_vector |  | interpolate_linear_real.from_vector |
| scifort_interpolate_linear_real_bridge | get_channels |  |  | scifort_interpolate_linear_real_get_channels |  | interpolate_linear_real.get_channels |
| scifort_interpolate_linear_real_bridge | get_dimensions |  |  | scifort_interpolate_linear_real_get_dimensions |  | interpolate_linear_real.get_dimensions |
| scifort_interpolate_linear_real_bridge | simplices |  |  | scifort_interpolate_linear_real_simplices |  | interpolate_linear_real.simplices |
| scifort_interpolate_linear_real_bridge | valid |  |  | scifort_interpolate_linear_real_valid |  | interpolate_linear_real.valid |
| scifort_interpolate_linear_real_bridge | value |  |  | scifort_interpolate_linear_real_value |  | interpolate_linear_real.value |
| scifort_interpolate_nearest_complex_bridge | evaluate_many |  |  | scifort_interpolate_nearest_complex_evaluate_many |  | interpolate_nearest_complex.evaluate_many |
| scifort_interpolate_nearest_complex_bridge | evaluate_one |  |  | scifort_interpolate_nearest_complex_evaluate_one |  | interpolate_nearest_complex.evaluate_one |
| scifort_interpolate_nearest_complex_bridge | from_matrix |  |  | scifort_interpolate_nearest_complex_from_matrix |  | interpolate_nearest_complex.from_matrix |
| scifort_interpolate_nearest_complex_bridge | from_vector |  |  | scifort_interpolate_nearest_complex_from_vector |  | interpolate_nearest_complex.from_vector |
| scifort_interpolate_nearest_complex_bridge | get_channels |  |  | scifort_interpolate_nearest_complex_get_channels |  | interpolate_nearest_complex.get_channels |
| scifort_interpolate_nearest_complex_bridge | get_dimensions |  |  | scifort_interpolate_nearest_complex_get_dimensions |  | interpolate_nearest_complex.get_dimensions |
| scifort_interpolate_nearest_complex_bridge | valid |  |  | scifort_interpolate_nearest_complex_valid |  | interpolate_nearest_complex.valid |
| scifort_interpolate_nearest_complex_bridge | value |  |  | scifort_interpolate_nearest_complex_value |  | interpolate_nearest_complex.value |
| scifort_interpolate_nearest_real_bridge | evaluate_many |  |  | scifort_interpolate_nearest_real_evaluate_many |  | interpolate_nearest_real.evaluate_many |
| scifort_interpolate_nearest_real_bridge | evaluate_one |  |  | scifort_interpolate_nearest_real_evaluate_one |  | interpolate_nearest_real.evaluate_one |
| scifort_interpolate_nearest_real_bridge | from_matrix |  |  | scifort_interpolate_nearest_real_from_matrix |  | interpolate_nearest_real.from_matrix |
| scifort_interpolate_nearest_real_bridge | from_vector |  |  | scifort_interpolate_nearest_real_from_vector |  | interpolate_nearest_real.from_vector |
| scifort_interpolate_nearest_real_bridge | get_channels |  |  | scifort_interpolate_nearest_real_get_channels |  | interpolate_nearest_real.get_channels |
| scifort_interpolate_nearest_real_bridge | get_dimensions |  |  | scifort_interpolate_nearest_real_get_dimensions |  | interpolate_nearest_real.get_dimensions |
| scifort_interpolate_nearest_real_bridge | valid |  |  | scifort_interpolate_nearest_real_valid |  | interpolate_nearest_real.valid |
| scifort_interpolate_nearest_real_bridge | value |  |  | scifort_interpolate_nearest_real_value |  | interpolate_nearest_real.value |
| scifort_interpolate_piecewise_callbacks_bridge | roots_with_solver |  |  | scifort_interpolate_piecewise_callbacks_roots_with_solver |  | interpolate_piecewise_callbacks.roots_with_solver |
| scifort_interpolate_piecewise_callbacks_bridge | solve_with_solver |  |  | scifort_interpolate_piecewise_callbacks_solve_with_solver |  | interpolate_piecewise_callbacks.solve_with_solver |
| scifort_interpolate_polynomial_ownership | aaa_complex_create |  |  | scifort_interpolate_aaa_complex_create |  | interpolate_polynomial_ownership.aaa_complex_create |
| scifort_interpolate_polynomial_ownership | aaa_complex_destroy |  |  | scifort_interpolate_aaa_complex_destroy |  | interpolate_polynomial_ownership.aaa_complex_destroy |
| scifort_interpolate_polynomial_ownership | aaa_real_create |  |  | scifort_interpolate_aaa_real_create |  | interpolate_polynomial_ownership.aaa_real_create |
| scifort_interpolate_polynomial_ownership | aaa_real_destroy |  |  | scifort_interpolate_aaa_real_destroy |  | interpolate_polynomial_ownership.aaa_real_destroy |
| scifort_interpolate_polynomial_ownership | bpoly_complex_create |  |  | scifort_interpolate_bpoly_complex_create |  | interpolate_polynomial_ownership.bpoly_complex_create |
| scifort_interpolate_polynomial_ownership | bpoly_complex_destroy |  |  | scifort_interpolate_bpoly_complex_destroy |  | interpolate_polynomial_ownership.bpoly_complex_destroy |
| scifort_interpolate_polynomial_ownership | bpoly_real_create |  |  | scifort_interpolate_bpoly_real_create |  | interpolate_polynomial_ownership.bpoly_real_create |
| scifort_interpolate_polynomial_ownership | bpoly_real_destroy |  |  | scifort_interpolate_bpoly_real_destroy |  | interpolate_polynomial_ownership.bpoly_real_destroy |
| scifort_interpolate_polynomial_ownership | bspline_channels_create |  |  | scifort_interpolate_bspline_channels_create |  | interpolate_polynomial_ownership.bspline_channels_create |
| scifort_interpolate_polynomial_ownership | bspline_channels_destroy |  |  | scifort_interpolate_bspline_channels_destroy |  | interpolate_polynomial_ownership.bspline_channels_destroy |
| scifort_interpolate_polynomial_ownership | bspline_scalar_create |  |  | scifort_interpolate_bspline_scalar_create |  | interpolate_polynomial_ownership.bspline_scalar_create |
| scifort_interpolate_polynomial_ownership | bspline_scalar_destroy |  |  | scifort_interpolate_bspline_scalar_destroy |  | interpolate_polynomial_ownership.bspline_scalar_destroy |
| scifort_interpolate_polynomial_ownership | cubic_channels_create |  |  | scifort_interpolate_cubic_channels_create |  | interpolate_polynomial_ownership.cubic_channels_create |
| scifort_interpolate_polynomial_ownership | cubic_channels_destroy |  |  | scifort_interpolate_cubic_channels_destroy |  | interpolate_polynomial_ownership.cubic_channels_destroy |
| scifort_interpolate_polynomial_ownership | cubic_scalar_create |  |  | scifort_interpolate_cubic_scalar_create |  | interpolate_polynomial_ownership.cubic_scalar_create |
| scifort_interpolate_polynomial_ownership | cubic_scalar_destroy |  |  | scifort_interpolate_cubic_scalar_destroy |  | interpolate_polynomial_ownership.cubic_scalar_destroy |
| scifort_interpolate_polynomial_ownership | fb_owned_box_aaa_complex |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_aaa_real |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_bpoly_complex |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_bpoly_real |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_bspline_channels |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_bspline_scalar |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_cubic_channels |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_cubic_scalar |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_grid_axis |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_legacy_complex |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_legacy_real |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_ppoly_complex |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_ppoly_real |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_regular_grid_complex |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_regular_grid_real |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_sphere |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_tck_bivariate |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_tck_parametric |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_tck_scalar |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_box_tck_state |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_aaa_complex |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_aaa_real |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_bpoly_complex |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_bpoly_real |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_bspline_channels |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_bspline_scalar |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_cubic_channels |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_cubic_scalar |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_grid_axis |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_legacy_complex |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_legacy_real |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_ppoly_complex |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_ppoly_real |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_regular_grid_complex |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_regular_grid_real |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_sphere |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_tck_bivariate |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_tck_parametric |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_tck_scalar |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | fb_owned_type_tck_state |  |  |  |  |  |
| scifort_interpolate_polynomial_ownership | grid_axis_create |  |  | scifort_interpolate_grid_axis_create |  | interpolate_polynomial_ownership.grid_axis_create |
| scifort_interpolate_polynomial_ownership | grid_axis_destroy |  |  | scifort_interpolate_grid_axis_destroy |  | interpolate_polynomial_ownership.grid_axis_destroy |
| scifort_interpolate_polynomial_ownership | legacy_complex_create |  |  | scifort_interpolate_legacy_complex_create |  | interpolate_polynomial_ownership.legacy_complex_create |
| scifort_interpolate_polynomial_ownership | legacy_complex_destroy |  |  | scifort_interpolate_legacy_complex_destroy |  | interpolate_polynomial_ownership.legacy_complex_destroy |
| scifort_interpolate_polynomial_ownership | legacy_real_create |  |  | scifort_interpolate_legacy_real_create |  | interpolate_polynomial_ownership.legacy_real_create |
| scifort_interpolate_polynomial_ownership | legacy_real_destroy |  |  | scifort_interpolate_legacy_real_destroy |  | interpolate_polynomial_ownership.legacy_real_destroy |
| scifort_interpolate_polynomial_ownership | ppoly_complex_create |  |  | scifort_interpolate_ppoly_complex_create |  | interpolate_polynomial_ownership.ppoly_complex_create |
| scifort_interpolate_polynomial_ownership | ppoly_complex_destroy |  |  | scifort_interpolate_ppoly_complex_destroy |  | interpolate_polynomial_ownership.ppoly_complex_destroy |
| scifort_interpolate_polynomial_ownership | ppoly_real_create |  |  | scifort_interpolate_ppoly_real_create |  | interpolate_polynomial_ownership.ppoly_real_create |
| scifort_interpolate_polynomial_ownership | ppoly_real_destroy |  |  | scifort_interpolate_ppoly_real_destroy |  | interpolate_polynomial_ownership.ppoly_real_destroy |
| scifort_interpolate_polynomial_ownership | regular_grid_complex_create |  |  | scifort_interpolate_regular_grid_complex_create |  | interpolate_polynomial_ownership.regular_grid_complex_create |
| scifort_interpolate_polynomial_ownership | regular_grid_complex_destroy |  |  | scifort_interpolate_regular_grid_complex_destroy |  | interpolate_polynomial_ownership.regular_grid_complex_destroy |
| scifort_interpolate_polynomial_ownership | regular_grid_real_create |  |  | scifort_interpolate_regular_grid_real_create |  | interpolate_polynomial_ownership.regular_grid_real_create |
| scifort_interpolate_polynomial_ownership | regular_grid_real_destroy |  |  | scifort_interpolate_regular_grid_real_destroy |  | interpolate_polynomial_ownership.regular_grid_real_destroy |
| scifort_interpolate_polynomial_ownership | sphere_create |  |  | scifort_interpolate_sphere_create |  | interpolate_polynomial_ownership.sphere_create |
| scifort_interpolate_polynomial_ownership | sphere_destroy |  |  | scifort_interpolate_sphere_destroy |  | interpolate_polynomial_ownership.sphere_destroy |
| scifort_interpolate_polynomial_ownership | tck_bivariate_create |  |  | scifort_interpolate_tck_bivariate_create |  | interpolate_polynomial_ownership.tck_bivariate_create |
| scifort_interpolate_polynomial_ownership | tck_bivariate_destroy |  |  | scifort_interpolate_tck_bivariate_destroy |  | interpolate_polynomial_ownership.tck_bivariate_destroy |
| scifort_interpolate_polynomial_ownership | tck_parametric_create |  |  | scifort_interpolate_tck_parametric_create |  | interpolate_polynomial_ownership.tck_parametric_create |
| scifort_interpolate_polynomial_ownership | tck_parametric_destroy |  |  | scifort_interpolate_tck_parametric_destroy |  | interpolate_polynomial_ownership.tck_parametric_destroy |
| scifort_interpolate_polynomial_ownership | tck_scalar_create |  |  | scifort_interpolate_tck_scalar_create |  | interpolate_polynomial_ownership.tck_scalar_create |
| scifort_interpolate_polynomial_ownership | tck_scalar_destroy |  |  | scifort_interpolate_tck_scalar_destroy |  | interpolate_polynomial_ownership.tck_scalar_destroy |
| scifort_interpolate_polynomial_ownership | tck_state_create |  |  | scifort_interpolate_tck_state_create |  | interpolate_polynomial_ownership.tck_state_create |
| scifort_interpolate_polynomial_ownership | tck_state_destroy |  |  | scifort_interpolate_tck_state_destroy |  | interpolate_polynomial_ownership.tck_state_destroy |
| scifort_interpolate_ppoly_complex_bridge | antiderivative |  |  | scifort_interpolate_ppoly_complex_antiderivative |  | interpolate_ppoly_complex.antiderivative |
| scifort_interpolate_ppoly_complex_bridge | channels |  |  | scifort_interpolate_ppoly_complex_channels |  | interpolate_ppoly_complex.channels |
| scifort_interpolate_ppoly_complex_bridge | coefficients |  |  | scifort_interpolate_ppoly_complex_coefficients |  | interpolate_ppoly_complex.coefficients |
| scifort_interpolate_ppoly_complex_bridge | derivative |  |  | scifort_interpolate_ppoly_complex_derivative |  | interpolate_ppoly_complex.derivative |
| scifort_interpolate_ppoly_complex_bridge | evaluate_array |  |  | scifort_interpolate_ppoly_complex_evaluate_array |  | interpolate_ppoly_complex.evaluate_array |
| scifort_interpolate_ppoly_complex_bridge | evaluate_scalar |  |  | scifort_interpolate_ppoly_complex_evaluate_scalar |  | interpolate_ppoly_complex.evaluate_scalar |
| scifort_interpolate_ppoly_complex_bridge | extend_channels |  |  | scifort_interpolate_ppoly_complex_extend_channels |  | interpolate_ppoly_complex.extend_channels |
| scifort_interpolate_ppoly_complex_bridge | extend_scalar |  |  | scifort_interpolate_ppoly_complex_extend_scalar |  | interpolate_ppoly_complex.extend_scalar |
| scifort_interpolate_ppoly_complex_bridge | from_channel |  |  | scifort_interpolate_ppoly_complex_from_channel |  | interpolate_ppoly_complex.from_channel |
| scifort_interpolate_ppoly_complex_bridge | from_other_basis |  |  | scifort_interpolate_ppoly_complex_from_other_basis |  | interpolate_ppoly_complex.from_other_basis |
| scifort_interpolate_ppoly_complex_bridge | from_scalar |  |  | scifort_interpolate_ppoly_complex_from_scalar |  | interpolate_ppoly_complex.from_scalar |
| scifort_interpolate_ppoly_complex_bridge | integral |  |  | scifort_interpolate_ppoly_complex_integral |  | interpolate_ppoly_complex.integral |
| scifort_interpolate_ppoly_complex_bridge | integrate |  |  | scifort_interpolate_ppoly_complex_integrate |  | interpolate_ppoly_complex.integrate |
| scifort_interpolate_ppoly_complex_bridge | knots |  |  | scifort_interpolate_ppoly_complex_knots |  | interpolate_ppoly_complex.knots |
| scifort_interpolate_ppoly_complex_bridge | valid |  |  | scifort_interpolate_ppoly_complex_valid |  | interpolate_ppoly_complex.valid |
| scifort_interpolate_ppoly_complex_bridge | value |  |  | scifort_interpolate_ppoly_complex_value |  | interpolate_ppoly_complex.value |
| scifort_interpolate_ppoly_complex_bridge | values_single_channel |  |  | scifort_interpolate_ppoly_complex_values_single_channel |  | interpolate_ppoly_complex.values_single_channel |
| scifort_interpolate_ppoly_real_bridge | antiderivative |  |  | scifort_interpolate_ppoly_real_antiderivative |  | interpolate_ppoly_real.antiderivative |
| scifort_interpolate_ppoly_real_bridge | channels |  |  | scifort_interpolate_ppoly_real_channels |  | interpolate_ppoly_real.channels |
| scifort_interpolate_ppoly_real_bridge | coefficients |  |  | scifort_interpolate_ppoly_real_coefficients |  | interpolate_ppoly_real.coefficients |
| scifort_interpolate_ppoly_real_bridge | derivative |  |  | scifort_interpolate_ppoly_real_derivative |  | interpolate_ppoly_real.derivative |
| scifort_interpolate_ppoly_real_bridge | evaluate_array |  |  | scifort_interpolate_ppoly_real_evaluate_array |  | interpolate_ppoly_real.evaluate_array |
| scifort_interpolate_ppoly_real_bridge | evaluate_scalar |  |  | scifort_interpolate_ppoly_real_evaluate_scalar |  | interpolate_ppoly_real.evaluate_scalar |
| scifort_interpolate_ppoly_real_bridge | extend_channels |  |  | scifort_interpolate_ppoly_real_extend_channels |  | interpolate_ppoly_real.extend_channels |
| scifort_interpolate_ppoly_real_bridge | extend_scalar |  |  | scifort_interpolate_ppoly_real_extend_scalar |  | interpolate_ppoly_real.extend_scalar |
| scifort_interpolate_ppoly_real_bridge | from_channel |  |  | scifort_interpolate_ppoly_real_from_channel |  | interpolate_ppoly_real.from_channel |
| scifort_interpolate_ppoly_real_bridge | from_other_basis |  |  | scifort_interpolate_ppoly_real_from_other_basis |  | interpolate_ppoly_real.from_other_basis |
| scifort_interpolate_ppoly_real_bridge | from_scalar |  |  | scifort_interpolate_ppoly_real_from_scalar |  | interpolate_ppoly_real.from_scalar |
| scifort_interpolate_ppoly_real_bridge | integral |  |  | scifort_interpolate_ppoly_real_integral |  | interpolate_ppoly_real.integral |
| scifort_interpolate_ppoly_real_bridge | integrate |  |  | scifort_interpolate_ppoly_real_integrate |  | interpolate_ppoly_real.integrate |
| scifort_interpolate_ppoly_real_bridge | knots |  |  | scifort_interpolate_ppoly_real_knots |  | interpolate_ppoly_real.knots |
| scifort_interpolate_ppoly_real_bridge | native_real_roots |  |  | scifort_interpolate_ppoly_real_native_real_roots |  | interpolate_ppoly_real.native_real_roots |
| scifort_interpolate_ppoly_real_bridge | roots_native |  |  | scifort_interpolate_ppoly_real_roots_native |  | interpolate_ppoly_real.roots_native |
| scifort_interpolate_ppoly_real_bridge | solve_native |  |  | scifort_interpolate_ppoly_real_solve_native |  | interpolate_ppoly_real.solve_native |
| scifort_interpolate_ppoly_real_bridge | valid |  |  | scifort_interpolate_ppoly_real_valid |  | interpolate_ppoly_real.valid |
| scifort_interpolate_ppoly_real_bridge | value |  |  | scifort_interpolate_ppoly_real_value |  | interpolate_ppoly_real.value |
| scifort_interpolate_ppoly_real_bridge | values_single_channel |  |  | scifort_interpolate_ppoly_real_values_single_channel |  | interpolate_ppoly_real.values_single_channel |
| scifort_interpolate_rbf_complex_bridge | evaluate_many |  |  | scifort_interpolate_rbf_complex_evaluate_many |  | interpolate_rbf_complex.evaluate_many |
| scifort_interpolate_rbf_complex_bridge | evaluate_one |  |  | scifort_interpolate_rbf_complex_evaluate_one |  | interpolate_rbf_complex.evaluate_one |
| scifort_interpolate_rbf_complex_bridge | from_matrix |  |  | scifort_interpolate_rbf_complex_from_matrix |  | interpolate_rbf_complex.from_matrix |
| scifort_interpolate_rbf_complex_bridge | from_vector |  |  | scifort_interpolate_rbf_complex_from_vector |  | interpolate_rbf_complex.from_vector |
| scifort_interpolate_rbf_complex_bridge | get_channels |  |  | scifort_interpolate_rbf_complex_get_channels |  | interpolate_rbf_complex.get_channels |
| scifort_interpolate_rbf_complex_bridge | get_dimensions |  |  | scifort_interpolate_rbf_complex_get_dimensions |  | interpolate_rbf_complex.get_dimensions |
| scifort_interpolate_rbf_complex_bridge | valid |  |  | scifort_interpolate_rbf_complex_valid |  | interpolate_rbf_complex.valid |
| scifort_interpolate_rbf_complex_bridge | value |  |  | scifort_interpolate_rbf_complex_value |  | interpolate_rbf_complex.value |
| scifort_interpolate_rbf_real_bridge | evaluate_many |  |  | scifort_interpolate_rbf_real_evaluate_many |  | interpolate_rbf_real.evaluate_many |
| scifort_interpolate_rbf_real_bridge | evaluate_one |  |  | scifort_interpolate_rbf_real_evaluate_one |  | interpolate_rbf_real.evaluate_one |
| scifort_interpolate_rbf_real_bridge | from_matrix |  |  | scifort_interpolate_rbf_real_from_matrix |  | interpolate_rbf_real.from_matrix |
| scifort_interpolate_rbf_real_bridge | from_vector |  |  | scifort_interpolate_rbf_real_from_vector |  | interpolate_rbf_real.from_vector |
| scifort_interpolate_rbf_real_bridge | get_channels |  |  | scifort_interpolate_rbf_real_get_channels |  | interpolate_rbf_real.get_channels |
| scifort_interpolate_rbf_real_bridge | get_dimensions |  |  | scifort_interpolate_rbf_real_get_dimensions |  | interpolate_rbf_real.get_dimensions |
| scifort_interpolate_rbf_real_bridge | valid |  |  | scifort_interpolate_rbf_real_valid |  | interpolate_rbf_real.valid |
| scifort_interpolate_rbf_real_bridge | value |  |  | scifort_interpolate_rbf_real_value |  | interpolate_rbf_real.value |
| scifort_interpolate_regular_grid_complex_bridge | channels |  |  | scifort_interpolate_regular_grid_complex_channels |  | interpolate_regular_grid_complex.channels |
| scifort_interpolate_regular_grid_complex_bridge | construct |  |  | scifort_interpolate_regular_grid_complex_construct |  | interpolate_regular_grid_complex.construct |
| scifort_interpolate_regular_grid_complex_bridge | dimensions |  |  | scifort_interpolate_regular_grid_complex_dimensions |  | interpolate_regular_grid_complex.dimensions |
| scifort_interpolate_regular_grid_complex_bridge | evaluate_channels |  |  | scifort_interpolate_regular_grid_complex_evaluate_channels |  | interpolate_regular_grid_complex.evaluate_channels |
| scifort_interpolate_regular_grid_complex_bridge | evaluate_many |  |  | scifort_interpolate_regular_grid_complex_evaluate_many |  | interpolate_regular_grid_complex.evaluate_many |
| scifort_interpolate_regular_grid_complex_bridge | evaluate_one |  |  | scifort_interpolate_regular_grid_complex_evaluate_one |  | interpolate_regular_grid_complex.evaluate_one |
| scifort_interpolate_regular_grid_complex_bridge | evaluate_values |  |  | scifort_interpolate_regular_grid_complex_evaluate_values |  | interpolate_regular_grid_complex.evaluate_values |
| scifort_interpolate_regular_grid_complex_bridge | valid |  |  | scifort_interpolate_regular_grid_complex_valid |  | interpolate_regular_grid_complex.valid |
| scifort_interpolate_regular_grid_real_bridge | channels |  |  | scifort_interpolate_regular_grid_real_channels |  | interpolate_regular_grid_real.channels |
| scifort_interpolate_regular_grid_real_bridge | construct |  |  | scifort_interpolate_regular_grid_real_construct |  | interpolate_regular_grid_real.construct |
| scifort_interpolate_regular_grid_real_bridge | dimensions |  |  | scifort_interpolate_regular_grid_real_dimensions |  | interpolate_regular_grid_real.dimensions |
| scifort_interpolate_regular_grid_real_bridge | evaluate_channels |  |  | scifort_interpolate_regular_grid_real_evaluate_channels |  | interpolate_regular_grid_real.evaluate_channels |
| scifort_interpolate_regular_grid_real_bridge | evaluate_many |  |  | scifort_interpolate_regular_grid_real_evaluate_many |  | interpolate_regular_grid_real.evaluate_many |
| scifort_interpolate_regular_grid_real_bridge | evaluate_one |  |  | scifort_interpolate_regular_grid_real_evaluate_one |  | interpolate_regular_grid_real.evaluate_one |
| scifort_interpolate_regular_grid_real_bridge | evaluate_values |  |  | scifort_interpolate_regular_grid_real_evaluate_values |  | interpolate_regular_grid_real.evaluate_values |
| scifort_interpolate_regular_grid_real_bridge | valid |  |  | scifort_interpolate_regular_grid_real_valid |  | interpolate_regular_grid_real.valid |
| scifort_interpolate_scattered_ownership | clough_complex_create |  |  | scifort_interpolate_clough_complex_create |  | interpolate_scattered_ownership.clough_complex_create |
| scifort_interpolate_scattered_ownership | clough_complex_destroy |  |  | scifort_interpolate_clough_complex_destroy |  | interpolate_scattered_ownership.clough_complex_destroy |
| scifort_interpolate_scattered_ownership | clough_real_create |  |  | scifort_interpolate_clough_real_create |  | interpolate_scattered_ownership.clough_real_create |
| scifort_interpolate_scattered_ownership | clough_real_destroy |  |  | scifort_interpolate_clough_real_destroy |  | interpolate_scattered_ownership.clough_real_destroy |
| scifort_interpolate_scattered_ownership | fb_owned_box_clough_complex |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_box_clough_real |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_box_linear_complex |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_box_linear_real |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_box_nearest_complex |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_box_nearest_real |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_box_rbf_complex |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_box_rbf_real |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_type_clough_complex |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_type_clough_real |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_type_linear_complex |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_type_linear_real |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_type_nearest_complex |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_type_nearest_real |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_type_rbf_complex |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | fb_owned_type_rbf_real |  |  |  |  |  |
| scifort_interpolate_scattered_ownership | linear_complex_create |  |  | scifort_interpolate_linear_complex_create |  | interpolate_scattered_ownership.linear_complex_create |
| scifort_interpolate_scattered_ownership | linear_complex_destroy |  |  | scifort_interpolate_linear_complex_destroy |  | interpolate_scattered_ownership.linear_complex_destroy |
| scifort_interpolate_scattered_ownership | linear_real_create |  |  | scifort_interpolate_linear_real_create |  | interpolate_scattered_ownership.linear_real_create |
| scifort_interpolate_scattered_ownership | linear_real_destroy |  |  | scifort_interpolate_linear_real_destroy |  | interpolate_scattered_ownership.linear_real_destroy |
| scifort_interpolate_scattered_ownership | nearest_complex_create |  |  | scifort_interpolate_nearest_complex_create |  | interpolate_scattered_ownership.nearest_complex_create |
| scifort_interpolate_scattered_ownership | nearest_complex_destroy |  |  | scifort_interpolate_nearest_complex_destroy |  | interpolate_scattered_ownership.nearest_complex_destroy |
| scifort_interpolate_scattered_ownership | nearest_real_create |  |  | scifort_interpolate_nearest_real_create |  | interpolate_scattered_ownership.nearest_real_create |
| scifort_interpolate_scattered_ownership | nearest_real_destroy |  |  | scifort_interpolate_nearest_real_destroy |  | interpolate_scattered_ownership.nearest_real_destroy |
| scifort_interpolate_scattered_ownership | rbf_complex_create |  |  | scifort_interpolate_rbf_complex_create |  | interpolate_scattered_ownership.rbf_complex_create |
| scifort_interpolate_scattered_ownership | rbf_complex_destroy |  |  | scifort_interpolate_rbf_complex_destroy |  | interpolate_scattered_ownership.rbf_complex_destroy |
| scifort_interpolate_scattered_ownership | rbf_real_create |  |  | scifort_interpolate_rbf_real_create |  | interpolate_scattered_ownership.rbf_real_create |
| scifort_interpolate_scattered_ownership | rbf_real_destroy |  |  | scifort_interpolate_rbf_real_destroy |  | interpolate_scattered_ownership.rbf_real_destroy |
| scifort_interpolate_smoothing_bridge | channels |  |  | scifort_interpolate_smoothing_channels |  | interpolate_smoothing.channels |
| scifort_interpolate_smoothing_bridge | scalar |  |  | scifort_interpolate_smoothing_scalar |  | interpolate_smoothing.scalar |
| scifort_interpolate_sphere_bridge | coefficients |  |  | scifort_interpolate_sphere_coefficients |  | interpolate_sphere.coefficients |
| scifort_interpolate_sphere_bridge | dimension |  |  | scifort_interpolate_sphere_dimension |  | interpolate_sphere.dimension |
| scifort_interpolate_sphere_bridge | evaluate_grid |  |  | scifort_interpolate_sphere_evaluate_grid |  | interpolate_sphere.evaluate_grid |
| scifort_interpolate_sphere_bridge | evaluate_points |  |  | scifort_interpolate_sphere_evaluate_points |  | interpolate_sphere.evaluate_points |
| scifort_interpolate_sphere_bridge | evaluate_scalar |  |  | scifort_interpolate_sphere_evaluate_scalar |  | interpolate_sphere.evaluate_scalar |
| scifort_interpolate_sphere_bridge | knots |  |  | scifort_interpolate_sphere_knots |  | interpolate_sphere.knots |
| scifort_interpolate_sphere_bridge | lsq_fit |  |  | scifort_interpolate_sphere_lsq_fit |  | interpolate_sphere.lsq_fit |
| scifort_interpolate_sphere_bridge | rank |  |  | scifort_interpolate_sphere_rank |  | interpolate_sphere.rank |
| scifort_interpolate_sphere_bridge | rect_fit |  |  | scifort_interpolate_sphere_rect_fit |  | interpolate_sphere.rect_fit |
| scifort_interpolate_sphere_bridge | residual |  |  | scifort_interpolate_sphere_residual |  | interpolate_sphere.residual |
| scifort_interpolate_sphere_bridge | smooth_fit |  |  | scifort_interpolate_sphere_smooth_fit |  | interpolate_sphere.smooth_fit |
| scifort_interpolate_sphere_bridge | valid |  |  | scifort_interpolate_sphere_valid |  | interpolate_sphere.valid |
| scifort_interpolate_tck_bivariate_bridge | coefficients |  |  | scifort_interpolate_tck_bivariate_coefficients |  | interpolate_tck_bivariate.coefficients |
| scifort_interpolate_tck_bivariate_bridge | degree_x |  |  | scifort_interpolate_tck_bivariate_degree_x |  | interpolate_tck_bivariate.degree_x |
| scifort_interpolate_tck_bivariate_bridge | degree_y |  |  | scifort_interpolate_tck_bivariate_degree_y |  | interpolate_tck_bivariate.degree_y |
| scifort_interpolate_tck_bivariate_bridge | derivative |  |  | scifort_interpolate_tck_bivariate_derivative |  | interpolate_tck_bivariate.derivative |
| scifort_interpolate_tck_bivariate_bridge | evaluate_grid |  |  | scifort_interpolate_tck_bivariate_evaluate_grid |  | interpolate_tck_bivariate.evaluate_grid |
| scifort_interpolate_tck_bivariate_bridge | evaluate_points |  |  | scifort_interpolate_tck_bivariate_evaluate_points |  | interpolate_tck_bivariate.evaluate_points |
| scifort_interpolate_tck_bivariate_bridge | evaluate_scalar |  |  | scifort_interpolate_tck_bivariate_evaluate_scalar |  | interpolate_tck_bivariate.evaluate_scalar |
| scifort_interpolate_tck_bivariate_bridge | from_values |  |  | scifort_interpolate_tck_bivariate_from_values |  | interpolate_tck_bivariate.from_values |
| scifort_interpolate_tck_bivariate_bridge | insert_knot |  |  | scifort_interpolate_tck_bivariate_insert_knot |  | interpolate_tck_bivariate.insert_knot |
| scifort_interpolate_tck_bivariate_bridge | integral |  |  | scifort_interpolate_tck_bivariate_integral |  | interpolate_tck_bivariate.integral |
| scifort_interpolate_tck_bivariate_bridge | knots_x |  |  | scifort_interpolate_tck_bivariate_knots_x |  | interpolate_tck_bivariate.knots_x |
| scifort_interpolate_tck_bivariate_bridge | knots_y |  |  | scifort_interpolate_tck_bivariate_knots_y |  | interpolate_tck_bivariate.knots_y |
| scifort_interpolate_tck_bivariate_bridge | rect_fit |  |  | scifort_interpolate_tck_bivariate_rect_fit |  | interpolate_tck_bivariate.rect_fit |
| scifort_interpolate_tck_bivariate_bridge | valid |  |  | scifort_interpolate_tck_bivariate_valid |  | interpolate_tck_bivariate.valid |
| scifort_interpolate_tck_parametric_bridge | channels |  |  | scifort_interpolate_tck_parametric_channels |  | interpolate_tck_parametric.channels |
| scifort_interpolate_tck_parametric_bridge | coefficients |  |  | scifort_interpolate_tck_parametric_coefficients |  | interpolate_tck_parametric.coefficients |
| scifort_interpolate_tck_parametric_bridge | degree |  |  | scifort_interpolate_tck_parametric_degree |  | interpolate_tck_parametric.degree |
| scifort_interpolate_tck_parametric_bridge | evaluate_array |  |  | scifort_interpolate_tck_parametric_evaluate_array |  | interpolate_tck_parametric.evaluate_array |
| scifort_interpolate_tck_parametric_bridge | evaluate_scalar |  |  | scifort_interpolate_tck_parametric_evaluate_scalar |  | interpolate_tck_parametric.evaluate_scalar |
| scifort_interpolate_tck_parametric_bridge | from_values |  |  | scifort_interpolate_tck_parametric_from_values |  | interpolate_tck_parametric.from_values |
| scifort_interpolate_tck_parametric_bridge | knots |  |  | scifort_interpolate_tck_parametric_knots |  | interpolate_tck_parametric.knots |
| scifort_interpolate_tck_parametric_bridge | parameters |  |  | scifort_interpolate_tck_parametric_parameters |  | interpolate_tck_parametric.parameters |
| scifort_interpolate_tck_parametric_bridge | valid |  |  | scifort_interpolate_tck_parametric_valid |  | interpolate_tck_parametric.valid |
| scifort_interpolate_tck_scalar_bridge | antiderivative |  |  | scifort_interpolate_tck_scalar_antiderivative |  | interpolate_tck_scalar.antiderivative |
| scifort_interpolate_tck_scalar_bridge | coefficients |  |  | scifort_interpolate_tck_scalar_coefficients |  | interpolate_tck_scalar.coefficients |
| scifort_interpolate_tck_scalar_bridge | degree |  |  | scifort_interpolate_tck_scalar_degree |  | interpolate_tck_scalar.degree |
| scifort_interpolate_tck_scalar_bridge | derivative |  |  | scifort_interpolate_tck_scalar_derivative |  | interpolate_tck_scalar.derivative |
| scifort_interpolate_tck_scalar_bridge | derivatives |  |  | scifort_interpolate_tck_scalar_derivatives |  | interpolate_tck_scalar.derivatives |
| scifort_interpolate_tck_scalar_bridge | evaluate_array |  |  | scifort_interpolate_tck_scalar_evaluate_array |  | interpolate_tck_scalar.evaluate_array |
| scifort_interpolate_tck_scalar_bridge | evaluate_scalar |  |  | scifort_interpolate_tck_scalar_evaluate_scalar |  | interpolate_tck_scalar.evaluate_scalar |
| scifort_interpolate_tck_scalar_bridge | from_values |  |  | scifort_interpolate_tck_scalar_from_values |  | interpolate_tck_scalar.from_values |
| scifort_interpolate_tck_scalar_bridge | integral |  |  | scifort_interpolate_tck_scalar_integral |  | interpolate_tck_scalar.integral |
| scifort_interpolate_tck_scalar_bridge | knots |  |  | scifort_interpolate_tck_scalar_knots |  | interpolate_tck_scalar.knots |
| scifort_interpolate_tck_scalar_bridge | ncoeff |  |  | scifort_interpolate_tck_scalar_ncoeff |  | interpolate_tck_scalar.ncoeff |
| scifort_interpolate_tck_scalar_bridge | valid |  |  | scifort_interpolate_tck_scalar_valid |  | interpolate_tck_scalar.valid |
| scifort_interpolate_tck_state_bridge | reset |  |  | scifort_interpolate_tck_state_reset |  | interpolate_tck_state.reset |
| scifort_interpolate_tck_state_bridge | valid |  |  | scifort_interpolate_tck_state_valid |  | interpolate_tck_state.valid |
| scifort_interpolative_bridge | interp_decomp_tol |  |  | scifort_id_adaptive_complex_interp_decomp_tol |  | id_adaptive_complex.interp_decomp_tol |
| scifort_interpolative_bridge | interpolative_svd_tol |  |  | scifort_id_adaptive_complex_interpolative_svd_tol |  | id_adaptive_complex.interpolative_svd_tol |
| scifort_interpolative_bridge | randomized_interp_decomp_tol |  |  | scifort_id_adaptive_complex_randomized_interp_decomp_tol |  | id_adaptive_complex.randomized_interp_decomp_tol |
| scifort_interpolative_bridge | randomized_interpolative_svd_tol |  |  | scifort_id_adaptive_complex_randomized_interpolative_svd_tol |  | id_adaptive_complex.randomized_interpolative_svd_tol |
| scifort_invgamma_probability_bridge | invgamma_cdf | scifort_invgamma_cdf_f64 | scifort_invgamma_cdf_vec_f64 |  | scifort_invgamma_cdf_elementwise_f64 | invgamma.cdf |
| scifort_invgamma_probability_bridge | invgamma_isf | scifort_invgamma_isf_f64 | scifort_invgamma_isf_vec_f64 |  | scifort_invgamma_isf_elementwise_f64 | invgamma.isf |
| scifort_invgamma_probability_bridge | invgamma_logcdf | scifort_invgamma_logcdf_f64 | scifort_invgamma_logcdf_vec_f64 |  | scifort_invgamma_logcdf_elementwise_f64 | invgamma.logcdf |
| scifort_invgamma_probability_bridge | invgamma_logpdf | scifort_invgamma_logpdf_f64 | scifort_invgamma_logpdf_vec_f64 |  | scifort_invgamma_logpdf_elementwise_f64 | invgamma.logpdf |
| scifort_invgamma_probability_bridge | invgamma_logsf | scifort_invgamma_logsf_f64 | scifort_invgamma_logsf_vec_f64 |  | scifort_invgamma_logsf_elementwise_f64 | invgamma.logsf |
| scifort_invgamma_probability_bridge | invgamma_pdf | scifort_invgamma_pdf_f64 | scifort_invgamma_pdf_vec_f64 |  | scifort_invgamma_pdf_elementwise_f64 | invgamma.pdf |
| scifort_invgamma_probability_bridge | invgamma_ppf | scifort_invgamma_ppf_f64 | scifort_invgamma_ppf_vec_f64 |  | scifort_invgamma_ppf_elementwise_f64 | invgamma.ppf |
| scifort_invgamma_probability_bridge | invgamma_sf | scifort_invgamma_sf_f64 | scifort_invgamma_sf_vec_f64 |  | scifort_invgamma_sf_elementwise_f64 | invgamma.sf |
| scifort_invgauss_probability_bridge | invgauss_cdf | scifort_invgauss_cdf_f64 | scifort_invgauss_cdf_vec_f64 |  | scifort_invgauss_cdf_elementwise_f64 | invgauss.cdf |
| scifort_invgauss_probability_bridge | invgauss_isf | scifort_invgauss_isf_f64 | scifort_invgauss_isf_vec_f64 |  | scifort_invgauss_isf_elementwise_f64 | invgauss.isf |
| scifort_invgauss_probability_bridge | invgauss_logcdf | scifort_invgauss_logcdf_f64 | scifort_invgauss_logcdf_vec_f64 |  | scifort_invgauss_logcdf_elementwise_f64 | invgauss.logcdf |
| scifort_invgauss_probability_bridge | invgauss_logpdf | scifort_invgauss_logpdf_f64 | scifort_invgauss_logpdf_vec_f64 |  | scifort_invgauss_logpdf_elementwise_f64 | invgauss.logpdf |
| scifort_invgauss_probability_bridge | invgauss_logsf | scifort_invgauss_logsf_f64 | scifort_invgauss_logsf_vec_f64 |  | scifort_invgauss_logsf_elementwise_f64 | invgauss.logsf |
| scifort_invgauss_probability_bridge | invgauss_pdf | scifort_invgauss_pdf_f64 | scifort_invgauss_pdf_vec_f64 |  | scifort_invgauss_pdf_elementwise_f64 | invgauss.pdf |
| scifort_invgauss_probability_bridge | invgauss_ppf | scifort_invgauss_ppf_f64 | scifort_invgauss_ppf_vec_f64 |  | scifort_invgauss_ppf_elementwise_f64 | invgauss.ppf |
| scifort_invgauss_probability_bridge | invgauss_sf | scifort_invgauss_sf_f64 | scifort_invgauss_sf_vec_f64 |  | scifort_invgauss_sf_elementwise_f64 | invgauss.sf |
| scifort_invweibull_probability_bridge | invweibull_cdf | scifort_invweibull_cdf_f64 | scifort_invweibull_cdf_vec_f64 |  | scifort_invweibull_cdf_elementwise_f64 | invweibull.cdf |
| scifort_invweibull_probability_bridge | invweibull_isf | scifort_invweibull_isf_f64 | scifort_invweibull_isf_vec_f64 |  | scifort_invweibull_isf_elementwise_f64 | invweibull.isf |
| scifort_invweibull_probability_bridge | invweibull_logcdf | scifort_invweibull_logcdf_f64 | scifort_invweibull_logcdf_vec_f64 |  | scifort_invweibull_logcdf_elementwise_f64 | invweibull.logcdf |
| scifort_invweibull_probability_bridge | invweibull_logpdf | scifort_invweibull_logpdf_f64 | scifort_invweibull_logpdf_vec_f64 |  | scifort_invweibull_logpdf_elementwise_f64 | invweibull.logpdf |
| scifort_invweibull_probability_bridge | invweibull_logsf | scifort_invweibull_logsf_f64 | scifort_invweibull_logsf_vec_f64 |  | scifort_invweibull_logsf_elementwise_f64 | invweibull.logsf |
| scifort_invweibull_probability_bridge | invweibull_pdf | scifort_invweibull_pdf_f64 | scifort_invweibull_pdf_vec_f64 |  | scifort_invweibull_pdf_elementwise_f64 | invweibull.pdf |
| scifort_invweibull_probability_bridge | invweibull_ppf | scifort_invweibull_ppf_f64 | scifort_invweibull_ppf_vec_f64 |  | scifort_invweibull_ppf_elementwise_f64 | invweibull.ppf |
| scifort_invweibull_probability_bridge | invweibull_sf | scifort_invweibull_sf_f64 | scifort_invweibull_sf_vec_f64 |  | scifort_invweibull_sf_elementwise_f64 | invweibull.sf |
| scifort_invwishart | invwishart_entropy |  |  | scifort_invwishart_entropy_f64 |  | invwishart.entropy |
| scifort_invwishart | invwishart_logpdf |  |  | scifort_invwishart_logpdf_f64 |  | invwishart.logpdf |
| scifort_invwishart | invwishart_mean |  |  | scifort_invwishart_mean_f64 |  | invwishart.mean |
| scifort_invwishart | invwishart_mode |  |  | scifort_invwishart_mode_f64 |  | invwishart.mode |
| scifort_invwishart | invwishart_pdf |  |  | scifort_invwishart_pdf_f64 |  | invwishart.pdf |
| scifort_invwishart | invwishart_rvs |  |  |  |  |  |
| scifort_invwishart | invwishart_rvs_array |  |  | scifort_invwishart_rvs_array_f64 |  | invwishart.rvs_array |
| scifort_invwishart | invwishart_status_invalid_parameter |  |  |  |  |  |
| scifort_invwishart | invwishart_status_invalid_shape |  |  |  |  |  |
| scifort_invwishart | invwishart_status_linalg_failure |  |  |  |  |  |
| scifort_invwishart | invwishart_status_success |  |  |  |  |  |
| scifort_invwishart | invwishart_var |  |  | scifort_invwishart_var_f64 |  | invwishart.var |
| scifort_irwinhall_probability_bridge | irwinhall_cdf | scifort_irwinhall_cdf_f64 | scifort_irwinhall_cdf_vec_f64 |  | scifort_irwinhall_cdf_elementwise_f64 | irwinhall.cdf |
| scifort_irwinhall_probability_bridge | irwinhall_isf | scifort_irwinhall_isf_f64 | scifort_irwinhall_isf_vec_f64 |  | scifort_irwinhall_isf_elementwise_f64 | irwinhall.isf |
| scifort_irwinhall_probability_bridge | irwinhall_logcdf | scifort_irwinhall_logcdf_f64 | scifort_irwinhall_logcdf_vec_f64 |  | scifort_irwinhall_logcdf_elementwise_f64 | irwinhall.logcdf |
| scifort_irwinhall_probability_bridge | irwinhall_logpdf | scifort_irwinhall_logpdf_f64 | scifort_irwinhall_logpdf_vec_f64 |  | scifort_irwinhall_logpdf_elementwise_f64 | irwinhall.logpdf |
| scifort_irwinhall_probability_bridge | irwinhall_logsf | scifort_irwinhall_logsf_f64 | scifort_irwinhall_logsf_vec_f64 |  | scifort_irwinhall_logsf_elementwise_f64 | irwinhall.logsf |
| scifort_irwinhall_probability_bridge | irwinhall_pdf | scifort_irwinhall_pdf_f64 | scifort_irwinhall_pdf_vec_f64 |  | scifort_irwinhall_pdf_elementwise_f64 | irwinhall.pdf |
| scifort_irwinhall_probability_bridge | irwinhall_ppf | scifort_irwinhall_ppf_f64 | scifort_irwinhall_ppf_vec_f64 |  | scifort_irwinhall_ppf_elementwise_f64 | irwinhall.ppf |
| scifort_irwinhall_probability_bridge | irwinhall_sf | scifort_irwinhall_sf_f64 | scifort_irwinhall_sf_vec_f64 |  | scifort_irwinhall_sf_elementwise_f64 | irwinhall.sf |
| scifort_jacobi_elliptic_values_bridge | values_ellipj |  |  | scifort_ellipj_f64 |  | jacobi_elliptic_values.ellipj |
| scifort_jacobi_elliptic_values_bridge | values_ellipj_array |  |  | scifort_ellipj_array_f64 |  | jacobi_elliptic_values.ellipj_array |
| scifort_jf_skew_t_probability_bridge | jf_skew_t_cdf | scifort_jf_skew_t_cdf_f64 | scifort_jf_skew_t_cdf_vec_f64 |  | scifort_jf_skew_t_cdf_elementwise_f64 | jf_skew_t.cdf |
| scifort_jf_skew_t_probability_bridge | jf_skew_t_isf | scifort_jf_skew_t_isf_f64 | scifort_jf_skew_t_isf_vec_f64 |  | scifort_jf_skew_t_isf_elementwise_f64 | jf_skew_t.isf |
| scifort_jf_skew_t_probability_bridge | jf_skew_t_logcdf | scifort_jf_skew_t_logcdf_f64 | scifort_jf_skew_t_logcdf_vec_f64 |  | scifort_jf_skew_t_logcdf_elementwise_f64 | jf_skew_t.logcdf |
| scifort_jf_skew_t_probability_bridge | jf_skew_t_logpdf | scifort_jf_skew_t_logpdf_f64 | scifort_jf_skew_t_logpdf_vec_f64 |  | scifort_jf_skew_t_logpdf_elementwise_f64 | jf_skew_t.logpdf |
| scifort_jf_skew_t_probability_bridge | jf_skew_t_logsf | scifort_jf_skew_t_logsf_f64 | scifort_jf_skew_t_logsf_vec_f64 |  | scifort_jf_skew_t_logsf_elementwise_f64 | jf_skew_t.logsf |
| scifort_jf_skew_t_probability_bridge | jf_skew_t_pdf | scifort_jf_skew_t_pdf_f64 | scifort_jf_skew_t_pdf_vec_f64 |  | scifort_jf_skew_t_pdf_elementwise_f64 | jf_skew_t.pdf |
| scifort_jf_skew_t_probability_bridge | jf_skew_t_ppf | scifort_jf_skew_t_ppf_f64 | scifort_jf_skew_t_ppf_vec_f64 |  | scifort_jf_skew_t_ppf_elementwise_f64 | jf_skew_t.ppf |
| scifort_jf_skew_t_probability_bridge | jf_skew_t_sf | scifort_jf_skew_t_sf_f64 | scifort_jf_skew_t_sf_vec_f64 |  | scifort_jf_skew_t_sf_elementwise_f64 | jf_skew_t.sf |
| scifort_johnsonsb_probability_bridge | johnsonsb_cdf | scifort_johnsonsb_cdf_f64 | scifort_johnsonsb_cdf_vec_f64 |  | scifort_johnsonsb_cdf_elementwise_f64 | johnsonsb.cdf |
| scifort_johnsonsb_probability_bridge | johnsonsb_isf | scifort_johnsonsb_isf_f64 | scifort_johnsonsb_isf_vec_f64 |  | scifort_johnsonsb_isf_elementwise_f64 | johnsonsb.isf |
| scifort_johnsonsb_probability_bridge | johnsonsb_logcdf | scifort_johnsonsb_logcdf_f64 | scifort_johnsonsb_logcdf_vec_f64 |  | scifort_johnsonsb_logcdf_elementwise_f64 | johnsonsb.logcdf |
| scifort_johnsonsb_probability_bridge | johnsonsb_logpdf | scifort_johnsonsb_logpdf_f64 | scifort_johnsonsb_logpdf_vec_f64 |  | scifort_johnsonsb_logpdf_elementwise_f64 | johnsonsb.logpdf |
| scifort_johnsonsb_probability_bridge | johnsonsb_logsf | scifort_johnsonsb_logsf_f64 | scifort_johnsonsb_logsf_vec_f64 |  | scifort_johnsonsb_logsf_elementwise_f64 | johnsonsb.logsf |
| scifort_johnsonsb_probability_bridge | johnsonsb_pdf | scifort_johnsonsb_pdf_f64 | scifort_johnsonsb_pdf_vec_f64 |  | scifort_johnsonsb_pdf_elementwise_f64 | johnsonsb.pdf |
| scifort_johnsonsb_probability_bridge | johnsonsb_ppf | scifort_johnsonsb_ppf_f64 | scifort_johnsonsb_ppf_vec_f64 |  | scifort_johnsonsb_ppf_elementwise_f64 | johnsonsb.ppf |
| scifort_johnsonsb_probability_bridge | johnsonsb_sf | scifort_johnsonsb_sf_f64 | scifort_johnsonsb_sf_vec_f64 |  | scifort_johnsonsb_sf_elementwise_f64 | johnsonsb.sf |
| scifort_johnsonsu_probability_bridge | johnsonsu_cdf | scifort_johnsonsu_cdf_f64 | scifort_johnsonsu_cdf_vec_f64 |  | scifort_johnsonsu_cdf_elementwise_f64 | johnsonsu.cdf |
| scifort_johnsonsu_probability_bridge | johnsonsu_isf | scifort_johnsonsu_isf_f64 | scifort_johnsonsu_isf_vec_f64 |  | scifort_johnsonsu_isf_elementwise_f64 | johnsonsu.isf |
| scifort_johnsonsu_probability_bridge | johnsonsu_logcdf | scifort_johnsonsu_logcdf_f64 | scifort_johnsonsu_logcdf_vec_f64 |  | scifort_johnsonsu_logcdf_elementwise_f64 | johnsonsu.logcdf |
| scifort_johnsonsu_probability_bridge | johnsonsu_logpdf | scifort_johnsonsu_logpdf_f64 | scifort_johnsonsu_logpdf_vec_f64 |  | scifort_johnsonsu_logpdf_elementwise_f64 | johnsonsu.logpdf |
| scifort_johnsonsu_probability_bridge | johnsonsu_logsf | scifort_johnsonsu_logsf_f64 | scifort_johnsonsu_logsf_vec_f64 |  | scifort_johnsonsu_logsf_elementwise_f64 | johnsonsu.logsf |
| scifort_johnsonsu_probability_bridge | johnsonsu_pdf | scifort_johnsonsu_pdf_f64 | scifort_johnsonsu_pdf_vec_f64 |  | scifort_johnsonsu_pdf_elementwise_f64 | johnsonsu.pdf |
| scifort_johnsonsu_probability_bridge | johnsonsu_ppf | scifort_johnsonsu_ppf_f64 | scifort_johnsonsu_ppf_vec_f64 |  | scifort_johnsonsu_ppf_elementwise_f64 | johnsonsu.ppf |
| scifort_johnsonsu_probability_bridge | johnsonsu_sf | scifort_johnsonsu_sf_f64 | scifort_johnsonsu_sf_vec_f64 |  | scifort_johnsonsu_sf_elementwise_f64 | johnsonsu.sf |
| scifort_kappa3_probability_bridge | kappa3_cdf | scifort_kappa3_cdf_f64 | scifort_kappa3_cdf_vec_f64 |  | scifort_kappa3_cdf_elementwise_f64 | kappa3.cdf |
| scifort_kappa3_probability_bridge | kappa3_isf | scifort_kappa3_isf_f64 | scifort_kappa3_isf_vec_f64 |  | scifort_kappa3_isf_elementwise_f64 | kappa3.isf |
| scifort_kappa3_probability_bridge | kappa3_logcdf | scifort_kappa3_logcdf_f64 | scifort_kappa3_logcdf_vec_f64 |  | scifort_kappa3_logcdf_elementwise_f64 | kappa3.logcdf |
| scifort_kappa3_probability_bridge | kappa3_logpdf | scifort_kappa3_logpdf_f64 | scifort_kappa3_logpdf_vec_f64 |  | scifort_kappa3_logpdf_elementwise_f64 | kappa3.logpdf |
| scifort_kappa3_probability_bridge | kappa3_logsf | scifort_kappa3_logsf_f64 | scifort_kappa3_logsf_vec_f64 |  | scifort_kappa3_logsf_elementwise_f64 | kappa3.logsf |
| scifort_kappa3_probability_bridge | kappa3_pdf | scifort_kappa3_pdf_f64 | scifort_kappa3_pdf_vec_f64 |  | scifort_kappa3_pdf_elementwise_f64 | kappa3.pdf |
| scifort_kappa3_probability_bridge | kappa3_ppf | scifort_kappa3_ppf_f64 | scifort_kappa3_ppf_vec_f64 |  | scifort_kappa3_ppf_elementwise_f64 | kappa3.ppf |
| scifort_kappa3_probability_bridge | kappa3_sf | scifort_kappa3_sf_f64 | scifort_kappa3_sf_vec_f64 |  | scifort_kappa3_sf_elementwise_f64 | kappa3.sf |
| scifort_kappa4_probability_bridge | kappa4_cdf | scifort_kappa4_cdf_f64 | scifort_kappa4_cdf_vec_f64 |  | scifort_kappa4_cdf_elementwise_f64 | kappa4.cdf |
| scifort_kappa4_probability_bridge | kappa4_isf | scifort_kappa4_isf_f64 | scifort_kappa4_isf_vec_f64 |  | scifort_kappa4_isf_elementwise_f64 | kappa4.isf |
| scifort_kappa4_probability_bridge | kappa4_logcdf | scifort_kappa4_logcdf_f64 | scifort_kappa4_logcdf_vec_f64 |  | scifort_kappa4_logcdf_elementwise_f64 | kappa4.logcdf |
| scifort_kappa4_probability_bridge | kappa4_logpdf | scifort_kappa4_logpdf_f64 | scifort_kappa4_logpdf_vec_f64 |  | scifort_kappa4_logpdf_elementwise_f64 | kappa4.logpdf |
| scifort_kappa4_probability_bridge | kappa4_logsf | scifort_kappa4_logsf_f64 | scifort_kappa4_logsf_vec_f64 |  | scifort_kappa4_logsf_elementwise_f64 | kappa4.logsf |
| scifort_kappa4_probability_bridge | kappa4_pdf | scifort_kappa4_pdf_f64 | scifort_kappa4_pdf_vec_f64 |  | scifort_kappa4_pdf_elementwise_f64 | kappa4.pdf |
| scifort_kappa4_probability_bridge | kappa4_ppf | scifort_kappa4_ppf_f64 | scifort_kappa4_ppf_vec_f64 |  | scifort_kappa4_ppf_elementwise_f64 | kappa4.ppf |
| scifort_kappa4_probability_bridge | kappa4_sf | scifort_kappa4_sf_f64 | scifort_kappa4_sf_vec_f64 |  | scifort_kappa4_sf_elementwise_f64 | kappa4.sf |
| scifort_kelvin_values_bridge | values_bei |  |  | scifort_bei_f64 |  | kelvin_values.bei |
| scifort_kelvin_values_bridge | values_bei_array |  |  | scifort_bei_array_f64 |  | kelvin_values.bei_array |
| scifort_kelvin_values_bridge | values_bei_zeros |  |  | scifort_bei_zeros_f64 |  | kelvin_values.bei_zeros |
| scifort_kelvin_values_bridge | values_beip |  |  | scifort_beip_f64 |  | kelvin_values.beip |
| scifort_kelvin_values_bridge | values_beip_array |  |  | scifort_beip_array_f64 |  | kelvin_values.beip_array |
| scifort_kelvin_values_bridge | values_beip_zeros |  |  | scifort_beip_zeros_f64 |  | kelvin_values.beip_zeros |
| scifort_kelvin_values_bridge | values_ber |  |  | scifort_ber_f64 |  | kelvin_values.ber |
| scifort_kelvin_values_bridge | values_ber_array |  |  | scifort_ber_array_f64 |  | kelvin_values.ber_array |
| scifort_kelvin_values_bridge | values_ber_zeros |  |  | scifort_ber_zeros_f64 |  | kelvin_values.ber_zeros |
| scifort_kelvin_values_bridge | values_berp |  |  | scifort_berp_f64 |  | kelvin_values.berp |
| scifort_kelvin_values_bridge | values_berp_array |  |  | scifort_berp_array_f64 |  | kelvin_values.berp_array |
| scifort_kelvin_values_bridge | values_berp_zeros |  |  | scifort_berp_zeros_f64 |  | kelvin_values.berp_zeros |
| scifort_kelvin_values_bridge | values_kei |  |  | scifort_kei_f64 |  | kelvin_values.kei |
| scifort_kelvin_values_bridge | values_kei_array |  |  | scifort_kei_array_f64 |  | kelvin_values.kei_array |
| scifort_kelvin_values_bridge | values_kei_zeros |  |  | scifort_kei_zeros_f64 |  | kelvin_values.kei_zeros |
| scifort_kelvin_values_bridge | values_keip |  |  | scifort_keip_f64 |  | kelvin_values.keip |
| scifort_kelvin_values_bridge | values_keip_array |  |  | scifort_keip_array_f64 |  | kelvin_values.keip_array |
| scifort_kelvin_values_bridge | values_keip_zeros |  |  | scifort_keip_zeros_f64 |  | kelvin_values.keip_zeros |
| scifort_kelvin_values_bridge | values_kelvin |  |  | scifort_kelvin_f64 |  | kelvin_values.kelvin |
| scifort_kelvin_values_bridge | values_kelvin_array |  |  | scifort_kelvin_array_f64 |  | kelvin_values.kelvin_array |
| scifort_kelvin_values_bridge | values_kelvin_zeros |  |  | scifort_kelvin_zeros_f64 |  | kelvin_values.kelvin_zeros |
| scifort_kelvin_values_bridge | values_ker |  |  | scifort_ker_f64 |  | kelvin_values.ker |
| scifort_kelvin_values_bridge | values_ker_array |  |  | scifort_ker_array_f64 |  | kelvin_values.ker_array |
| scifort_kelvin_values_bridge | values_ker_zeros |  |  | scifort_ker_zeros_f64 |  | kelvin_values.ker_zeros |
| scifort_kelvin_values_bridge | values_kerp |  |  | scifort_kerp_f64 |  | kelvin_values.kerp |
| scifort_kelvin_values_bridge | values_kerp_array |  |  | scifort_kerp_array_f64 |  | kelvin_values.kerp_array |
| scifort_kelvin_values_bridge | values_kerp_zeros |  |  | scifort_kerp_zeros_f64 |  | kelvin_values.kerp_zeros |
| scifort_ksone_probability_bridge | ksone_cdf | scifort_ksone_cdf_f64 | scifort_ksone_cdf_vec_f64 |  | scifort_ksone_cdf_elementwise_f64 | ksone.cdf |
| scifort_ksone_probability_bridge | ksone_isf | scifort_ksone_isf_f64 | scifort_ksone_isf_vec_f64 |  | scifort_ksone_isf_elementwise_f64 | ksone.isf |
| scifort_ksone_probability_bridge | ksone_logcdf | scifort_ksone_logcdf_f64 | scifort_ksone_logcdf_vec_f64 |  | scifort_ksone_logcdf_elementwise_f64 | ksone.logcdf |
| scifort_ksone_probability_bridge | ksone_logpdf | scifort_ksone_logpdf_f64 | scifort_ksone_logpdf_vec_f64 |  | scifort_ksone_logpdf_elementwise_f64 | ksone.logpdf |
| scifort_ksone_probability_bridge | ksone_logsf | scifort_ksone_logsf_f64 | scifort_ksone_logsf_vec_f64 |  | scifort_ksone_logsf_elementwise_f64 | ksone.logsf |
| scifort_ksone_probability_bridge | ksone_pdf | scifort_ksone_pdf_f64 | scifort_ksone_pdf_vec_f64 |  | scifort_ksone_pdf_elementwise_f64 | ksone.pdf |
| scifort_ksone_probability_bridge | ksone_ppf | scifort_ksone_ppf_f64 | scifort_ksone_ppf_vec_f64 |  | scifort_ksone_ppf_elementwise_f64 | ksone.ppf |
| scifort_ksone_probability_bridge | ksone_sf | scifort_ksone_sf_f64 | scifort_ksone_sf_vec_f64 |  | scifort_ksone_sf_elementwise_f64 | ksone.sf |
| scifort_kstwo_probability_bridge | kstwo_cdf | scifort_kstwo_cdf_f64 | scifort_kstwo_cdf_vec_f64 |  | scifort_kstwo_cdf_elementwise_f64 | kstwo.cdf |
| scifort_kstwo_probability_bridge | kstwo_isf | scifort_kstwo_isf_f64 | scifort_kstwo_isf_vec_f64 |  | scifort_kstwo_isf_elementwise_f64 | kstwo.isf |
| scifort_kstwo_probability_bridge | kstwo_logcdf | scifort_kstwo_logcdf_f64 | scifort_kstwo_logcdf_vec_f64 |  | scifort_kstwo_logcdf_elementwise_f64 | kstwo.logcdf |
| scifort_kstwo_probability_bridge | kstwo_logpdf | scifort_kstwo_logpdf_f64 | scifort_kstwo_logpdf_vec_f64 |  | scifort_kstwo_logpdf_elementwise_f64 | kstwo.logpdf |
| scifort_kstwo_probability_bridge | kstwo_logsf | scifort_kstwo_logsf_f64 | scifort_kstwo_logsf_vec_f64 |  | scifort_kstwo_logsf_elementwise_f64 | kstwo.logsf |
| scifort_kstwo_probability_bridge | kstwo_pdf | scifort_kstwo_pdf_f64 | scifort_kstwo_pdf_vec_f64 |  | scifort_kstwo_pdf_elementwise_f64 | kstwo.pdf |
| scifort_kstwo_probability_bridge | kstwo_ppf | scifort_kstwo_ppf_f64 | scifort_kstwo_ppf_vec_f64 |  | scifort_kstwo_ppf_elementwise_f64 | kstwo.ppf |
| scifort_kstwo_probability_bridge | kstwo_sf | scifort_kstwo_sf_f64 | scifort_kstwo_sf_vec_f64 |  | scifort_kstwo_sf_elementwise_f64 | kstwo.sf |
| scifort_kstwobign_probability_bridge | kstwobign_cdf | scifort_kstwobign_cdf_f64 | scifort_kstwobign_cdf_vec_f64 |  | scifort_kstwobign_cdf_elementwise_f64 | kstwobign.cdf |
| scifort_kstwobign_probability_bridge | kstwobign_isf | scifort_kstwobign_isf_f64 | scifort_kstwobign_isf_vec_f64 |  | scifort_kstwobign_isf_elementwise_f64 | kstwobign.isf |
| scifort_kstwobign_probability_bridge | kstwobign_logcdf | scifort_kstwobign_logcdf_f64 | scifort_kstwobign_logcdf_vec_f64 |  | scifort_kstwobign_logcdf_elementwise_f64 | kstwobign.logcdf |
| scifort_kstwobign_probability_bridge | kstwobign_logpdf | scifort_kstwobign_logpdf_f64 | scifort_kstwobign_logpdf_vec_f64 |  | scifort_kstwobign_logpdf_elementwise_f64 | kstwobign.logpdf |
| scifort_kstwobign_probability_bridge | kstwobign_logsf | scifort_kstwobign_logsf_f64 | scifort_kstwobign_logsf_vec_f64 |  | scifort_kstwobign_logsf_elementwise_f64 | kstwobign.logsf |
| scifort_kstwobign_probability_bridge | kstwobign_pdf | scifort_kstwobign_pdf_f64 | scifort_kstwobign_pdf_vec_f64 |  | scifort_kstwobign_pdf_elementwise_f64 | kstwobign.pdf |
| scifort_kstwobign_probability_bridge | kstwobign_ppf | scifort_kstwobign_ppf_f64 | scifort_kstwobign_ppf_vec_f64 |  | scifort_kstwobign_ppf_elementwise_f64 | kstwobign.ppf |
| scifort_kstwobign_probability_bridge | kstwobign_sf | scifort_kstwobign_sf_f64 | scifort_kstwobign_sf_vec_f64 |  | scifort_kstwobign_sf_elementwise_f64 | kstwobign.sf |
| scifort_lambert_values_bridge | values_lambertw |  |  | scifort_complex_lambertw_f64 |  | lambert_values.lambertw |
| scifort_lambert_values_bridge | values_lambertw_array |  |  | scifort_complex_lambertw_array_f64 |  | lambert_values.lambertw_array |
| scifort_lambert_values_bridge | values_wrightomega |  |  | scifort_complex_wrightomega_f64 |  | lambert_values.wrightomega |
| scifort_lambert_values_bridge | values_wrightomega_array |  |  | scifort_complex_wrightomega_array_f64 |  | lambert_values.wrightomega_array |
| scifort_lambert_values_bridge | values_wrightomega_real |  |  | scifort_wrightomega_f64 |  | lambert_values.wrightomega_real |
| scifort_lambert_values_bridge | values_wrightomega_real_array |  |  | scifort_wrightomega_array_f64 |  | lambert_values.wrightomega_real_array |
| scifort_landau_probability_bridge | landau_cdf | scifort_landau_cdf_f64 | scifort_landau_cdf_vec_f64 |  | scifort_landau_cdf_elementwise_f64 | landau.cdf |
| scifort_landau_probability_bridge | landau_isf | scifort_landau_isf_f64 | scifort_landau_isf_vec_f64 |  | scifort_landau_isf_elementwise_f64 | landau.isf |
| scifort_landau_probability_bridge | landau_logcdf | scifort_landau_logcdf_f64 | scifort_landau_logcdf_vec_f64 |  | scifort_landau_logcdf_elementwise_f64 | landau.logcdf |
| scifort_landau_probability_bridge | landau_logpdf | scifort_landau_logpdf_f64 | scifort_landau_logpdf_vec_f64 |  | scifort_landau_logpdf_elementwise_f64 | landau.logpdf |
| scifort_landau_probability_bridge | landau_logsf | scifort_landau_logsf_f64 | scifort_landau_logsf_vec_f64 |  | scifort_landau_logsf_elementwise_f64 | landau.logsf |
| scifort_landau_probability_bridge | landau_pdf | scifort_landau_pdf_f64 | scifort_landau_pdf_vec_f64 |  | scifort_landau_pdf_elementwise_f64 | landau.pdf |
| scifort_landau_probability_bridge | landau_ppf | scifort_landau_ppf_f64 | scifort_landau_ppf_vec_f64 |  | scifort_landau_ppf_elementwise_f64 | landau.ppf |
| scifort_landau_probability_bridge | landau_sf | scifort_landau_sf_f64 | scifort_landau_sf_vec_f64 |  | scifort_landau_sf_elementwise_f64 | landau.sf |
| scifort_laplace | laplace_cdf | scifort_laplace_cdf_f64 | scifort_laplace_cdf_vec_f64 |  | scifort_laplace_cdf_elementwise_f64 | laplace.cdf |
| scifort_laplace | laplace_isf | scifort_laplace_isf_f64 | scifort_laplace_isf_vec_f64 |  | scifort_laplace_isf_elementwise_f64 | laplace.isf |
| scifort_laplace | laplace_logcdf | scifort_laplace_logcdf_f64 | scifort_laplace_logcdf_vec_f64 |  | scifort_laplace_logcdf_elementwise_f64 | laplace.logcdf |
| scifort_laplace | laplace_logpdf | scifort_laplace_logpdf_f64 | scifort_laplace_logpdf_vec_f64 |  | scifort_laplace_logpdf_elementwise_f64 | laplace.logpdf |
| scifort_laplace | laplace_logsf | scifort_laplace_logsf_f64 | scifort_laplace_logsf_vec_f64 |  | scifort_laplace_logsf_elementwise_f64 | laplace.logsf |
| scifort_laplace | laplace_pdf | scifort_laplace_pdf_f64 | scifort_laplace_pdf_vec_f64 |  | scifort_laplace_pdf_elementwise_f64 | laplace.pdf |
| scifort_laplace | laplace_ppf | scifort_laplace_ppf_f64 | scifort_laplace_ppf_vec_f64 |  | scifort_laplace_ppf_elementwise_f64 | laplace.ppf |
| scifort_laplace | laplace_sf | scifort_laplace_sf_f64 | scifort_laplace_sf_vec_f64 |  | scifort_laplace_sf_elementwise_f64 | laplace.sf |
| scifort_laplace_asymmetric_probability_bridge | laplace_asymmetric_cdf | scifort_laplace_asymmetric_cdf_f64 | scifort_laplace_asymmetric_cdf_vec_f64 |  | scifort_laplace_asymmetric_cdf_elementwise_f64 | laplace_asymmetric.cdf |
| scifort_laplace_asymmetric_probability_bridge | laplace_asymmetric_isf | scifort_laplace_asymmetric_isf_f64 | scifort_laplace_asymmetric_isf_vec_f64 |  | scifort_laplace_asymmetric_isf_elementwise_f64 | laplace_asymmetric.isf |
| scifort_laplace_asymmetric_probability_bridge | laplace_asymmetric_logcdf | scifort_laplace_asymmetric_logcdf_f64 | scifort_laplace_asymmetric_logcdf_vec_f64 |  | scifort_laplace_asymmetric_logcdf_elementwise_f64 | laplace_asymmetric.logcdf |
| scifort_laplace_asymmetric_probability_bridge | laplace_asymmetric_logpdf | scifort_laplace_asymmetric_logpdf_f64 | scifort_laplace_asymmetric_logpdf_vec_f64 |  | scifort_laplace_asymmetric_logpdf_elementwise_f64 | laplace_asymmetric.logpdf |
| scifort_laplace_asymmetric_probability_bridge | laplace_asymmetric_logsf | scifort_laplace_asymmetric_logsf_f64 | scifort_laplace_asymmetric_logsf_vec_f64 |  | scifort_laplace_asymmetric_logsf_elementwise_f64 | laplace_asymmetric.logsf |
| scifort_laplace_asymmetric_probability_bridge | laplace_asymmetric_pdf | scifort_laplace_asymmetric_pdf_f64 | scifort_laplace_asymmetric_pdf_vec_f64 |  | scifort_laplace_asymmetric_pdf_elementwise_f64 | laplace_asymmetric.pdf |
| scifort_laplace_asymmetric_probability_bridge | laplace_asymmetric_ppf | scifort_laplace_asymmetric_ppf_f64 | scifort_laplace_asymmetric_ppf_vec_f64 |  | scifort_laplace_asymmetric_ppf_elementwise_f64 | laplace_asymmetric.ppf |
| scifort_laplace_asymmetric_probability_bridge | laplace_asymmetric_sf | scifort_laplace_asymmetric_sf_f64 | scifort_laplace_asymmetric_sf_vec_f64 |  | scifort_laplace_asymmetric_sf_elementwise_f64 | laplace_asymmetric.sf |
| scifort_legendre_elliptic_values_bridge | values_ellipe |  |  | scifort_ellipe_f64 |  | legendre_elliptic_values.ellipe |
| scifort_legendre_elliptic_values_bridge | values_ellipe_array |  |  | scifort_ellipe_array_f64 |  | legendre_elliptic_values.ellipe_array |
| scifort_legendre_elliptic_values_bridge | values_ellipeinc |  |  | scifort_ellipeinc_f64 |  | legendre_elliptic_values.ellipeinc |
| scifort_legendre_elliptic_values_bridge | values_ellipeinc_array |  |  | scifort_ellipeinc_array_f64 |  | legendre_elliptic_values.ellipeinc_array |
| scifort_legendre_elliptic_values_bridge | values_ellipk |  |  | scifort_ellipk_f64 |  | legendre_elliptic_values.ellipk |
| scifort_legendre_elliptic_values_bridge | values_ellipk_array |  |  | scifort_ellipk_array_f64 |  | legendre_elliptic_values.ellipk_array |
| scifort_legendre_elliptic_values_bridge | values_ellipkinc |  |  | scifort_ellipkinc_f64 |  | legendre_elliptic_values.ellipkinc |
| scifort_legendre_elliptic_values_bridge | values_ellipkinc_array |  |  | scifort_ellipkinc_array_f64 |  | legendre_elliptic_values.ellipkinc_array |
| scifort_legendre_elliptic_values_bridge | values_ellipkm1 |  |  | scifort_ellipkm1_f64 |  | legendre_elliptic_values.ellipkm1 |
| scifort_legendre_elliptic_values_bridge | values_ellipkm1_array |  |  | scifort_ellipkm1_array_f64 |  | legendre_elliptic_values.ellipkm1_array |
| scifort_levy_l_probability_bridge | levy_l_cdf | scifort_levy_l_cdf_f64 | scifort_levy_l_cdf_vec_f64 |  | scifort_levy_l_cdf_elementwise_f64 | levy_l.cdf |
| scifort_levy_l_probability_bridge | levy_l_isf | scifort_levy_l_isf_f64 | scifort_levy_l_isf_vec_f64 |  | scifort_levy_l_isf_elementwise_f64 | levy_l.isf |
| scifort_levy_l_probability_bridge | levy_l_logcdf | scifort_levy_l_logcdf_f64 | scifort_levy_l_logcdf_vec_f64 |  | scifort_levy_l_logcdf_elementwise_f64 | levy_l.logcdf |
| scifort_levy_l_probability_bridge | levy_l_logpdf | scifort_levy_l_logpdf_f64 | scifort_levy_l_logpdf_vec_f64 |  | scifort_levy_l_logpdf_elementwise_f64 | levy_l.logpdf |
| scifort_levy_l_probability_bridge | levy_l_logsf | scifort_levy_l_logsf_f64 | scifort_levy_l_logsf_vec_f64 |  | scifort_levy_l_logsf_elementwise_f64 | levy_l.logsf |
| scifort_levy_l_probability_bridge | levy_l_pdf | scifort_levy_l_pdf_f64 | scifort_levy_l_pdf_vec_f64 |  | scifort_levy_l_pdf_elementwise_f64 | levy_l.pdf |
| scifort_levy_l_probability_bridge | levy_l_ppf | scifort_levy_l_ppf_f64 | scifort_levy_l_ppf_vec_f64 |  | scifort_levy_l_ppf_elementwise_f64 | levy_l.ppf |
| scifort_levy_l_probability_bridge | levy_l_sf | scifort_levy_l_sf_f64 | scifort_levy_l_sf_vec_f64 |  | scifort_levy_l_sf_elementwise_f64 | levy_l.sf |
| scifort_levy_probability_bridge | levy_cdf | scifort_levy_cdf_f64 | scifort_levy_cdf_vec_f64 |  | scifort_levy_cdf_elementwise_f64 | levy.cdf |
| scifort_levy_probability_bridge | levy_isf | scifort_levy_isf_f64 | scifort_levy_isf_vec_f64 |  | scifort_levy_isf_elementwise_f64 | levy.isf |
| scifort_levy_probability_bridge | levy_logcdf | scifort_levy_logcdf_f64 | scifort_levy_logcdf_vec_f64 |  | scifort_levy_logcdf_elementwise_f64 | levy.logcdf |
| scifort_levy_probability_bridge | levy_logpdf | scifort_levy_logpdf_f64 | scifort_levy_logpdf_vec_f64 |  | scifort_levy_logpdf_elementwise_f64 | levy.logpdf |
| scifort_levy_probability_bridge | levy_logsf | scifort_levy_logsf_f64 | scifort_levy_logsf_vec_f64 |  | scifort_levy_logsf_elementwise_f64 | levy.logsf |
| scifort_levy_probability_bridge | levy_pdf | scifort_levy_pdf_f64 | scifort_levy_pdf_vec_f64 |  | scifort_levy_pdf_elementwise_f64 | levy.pdf |
| scifort_levy_probability_bridge | levy_ppf | scifort_levy_ppf_f64 | scifort_levy_ppf_vec_f64 |  | scifort_levy_ppf_elementwise_f64 | levy.ppf |
| scifort_levy_probability_bridge | levy_sf | scifort_levy_sf_f64 | scifort_levy_sf_vec_f64 |  | scifort_levy_sf_elementwise_f64 | levy.sf |
| scifort_levy_stable_probability_bridge | levy_stable_cdf | scifort_levy_stable_cdf_f64 | scifort_levy_stable_cdf_vec_f64 |  | scifort_levy_stable_cdf_elementwise_f64 | levy_stable.cdf |
| scifort_levy_stable_probability_bridge | levy_stable_isf | scifort_levy_stable_isf_f64 | scifort_levy_stable_isf_vec_f64 |  | scifort_levy_stable_isf_elementwise_f64 | levy_stable.isf |
| scifort_levy_stable_probability_bridge | levy_stable_logcdf | scifort_levy_stable_logcdf_f64 | scifort_levy_stable_logcdf_vec_f64 |  | scifort_levy_stable_logcdf_elementwise_f64 | levy_stable.logcdf |
| scifort_levy_stable_probability_bridge | levy_stable_logpdf | scifort_levy_stable_logpdf_f64 | scifort_levy_stable_logpdf_vec_f64 |  | scifort_levy_stable_logpdf_elementwise_f64 | levy_stable.logpdf |
| scifort_levy_stable_probability_bridge | levy_stable_logsf | scifort_levy_stable_logsf_f64 | scifort_levy_stable_logsf_vec_f64 |  | scifort_levy_stable_logsf_elementwise_f64 | levy_stable.logsf |
| scifort_levy_stable_probability_bridge | levy_stable_pdf | scifort_levy_stable_pdf_f64 | scifort_levy_stable_pdf_vec_f64 |  | scifort_levy_stable_pdf_elementwise_f64 | levy_stable.pdf |
| scifort_levy_stable_probability_bridge | levy_stable_ppf | scifort_levy_stable_ppf_f64 | scifort_levy_stable_ppf_vec_f64 |  | scifort_levy_stable_ppf_elementwise_f64 | levy_stable.ppf |
| scifort_levy_stable_probability_bridge | levy_stable_sf | scifort_levy_stable_sf_f64 | scifort_levy_stable_sf_vec_f64 |  | scifort_levy_stable_sf_elementwise_f64 | levy_stable.sf |
| scifort_linalg | cholesky_lower |  |  | scifort_cholesky_lower_f64 |  | linalg.cholesky_lower |
| scifort_linalg | linalg_status_invalid_shape |  |  |  |  |  |
| scifort_linalg | linalg_status_no_convergence |  |  |  |  |  |
| scifort_linalg | linalg_status_not_positive_definite |  |  |  |  |  |
| scifort_linalg | linalg_status_not_positive_semidefinite |  |  |  |  |  |
| scifort_linalg | linalg_status_singular |  |  |  |  |  |
| scifort_linalg | linalg_status_success |  |  |  |  |  |
| scifort_linalg | psd_decompose |  |  | scifort_psd_decompose_f64 |  | linalg.psd_decompose |
| scifort_linalg | solve_lower |  |  | scifort_solve_lower_f64 |  | linalg.solve_lower |
| scifort_linalg | symmetric_eigen_jacobi |  |  | scifort_symmetric_eigen_jacobi_f64 |  | linalg.symmetric_eigen_jacobi |
| scifort_linalg_balance | matrix_balance |  |  | scifort_balance_complex_matrix_balance_f64 |  | balance_complex.matrix_balance |
| scifort_linalg_banded | cho_solve_banded |  |  | scifort_complex_cho_solve_banded_matrix_f64 |  | banded_complex_matrix.cho_solve_banded |
| scifort_linalg_banded | cholesky_banded |  |  | scifort_complex_cholesky_banded_f64 |  | banded_complex.cholesky_banded |
| scifort_linalg_banded | lu_factor_banded |  |  | scifort_complex_lu_factor_banded_f64 |  | banded_complex.lu_factor_banded |
| scifort_linalg_banded | lu_solve_banded |  |  | scifort_complex_lu_solve_banded_matrix_f64 |  | banded_complex_matrix.lu_solve_banded |
| scifort_linalg_banded | solve_banded |  |  | scifort_complex_solve_banded_matrix_f64 |  | banded_complex_matrix.solve_banded |
| scifort_linalg_banded | solveh_banded |  |  | scifort_complex_solveh_banded_matrix_f64 |  | banded_complex_matrix.solveh_banded |
| scifort_linalg_banded_eigen | eig_banded |  |  | scifort_banded_eigen_complex_eig_banded_f64 |  | banded_eigen_complex.eig_banded |
| scifort_linalg_banded_eigen | eigh_tridiagonal |  |  | scifort_tridiagonal_eigen_eigh_tridiagonal_f64 |  | tridiagonal_eigen.eigh_tridiagonal |
| scifort_linalg_banded_eigen | eigvals_banded |  |  | scifort_banded_eigen_complex_eigvals_banded_f64 |  | banded_eigen_complex.eigvals_banded |
| scifort_linalg_banded_eigen | eigvalsh_tridiagonal |  |  | scifort_tridiagonal_eigen_eigvalsh_tridiagonal_f64 |  | tridiagonal_eigen.eigvalsh_tridiagonal |
| scifort_linalg_banded_tridiagonal | band_to_tridiagonal |  |  | scifort_band_reduce_complex_band_to_tridiagonal |  | band_reduce_complex.band_to_tridiagonal |
| scifort_linalg_cdf2rdf | cdf2rdf |  |  | scifort_eig_real_basis_real_values_batch_cdf2rdf |  | eig_real_basis_real_values_batch.cdf2rdf |
| scifort_linalg_circulant | circulant |  |  | scifort_matrix_circulant_complex_circulant_f64 |  | matrix_circulant_complex.circulant |
| scifort_linalg_circulant | solve_circulant |  |  | scifort_matrix_circulant_complex_matrix_solve_circulant_f64 |  | matrix_circulant_complex_matrix.solve_circulant |
| scifort_linalg_companion | companion |  |  | scifort_matrix_companion_integer_batch_companion_f64 |  | matrix_companion_integer_batch.companion |
| scifort_linalg_companion | fiedler_companion |  |  | scifort_matrix_companion_integer_batch_fiedler_companion_f64 |  | matrix_companion_integer_batch.fiedler_companion |
| scifort_linalg_convolution_matrix | convolution_matrix |  |  | scifort_matrix_convolution_integer_batch_convolution_matrix_i32 |  | matrix_convolution_integer_batch.convolution_matrix |
| scifort_linalg_convolution_matrix | convolution_matrix_rows |  |  |  |  |  |
| scifort_linalg_cossin | cossin |  |  | scifort_cs_decomp_complex_cossin |  | cs_decomp_complex.cossin |
| scifort_linalg_cossin | cossin_separate |  |  | scifort_cs_decomp_complex_cossin_separate |  | cs_decomp_complex.cossin_separate |
| scifort_linalg_dense | cho_factor |  |  | scifort_complex_cho_factor_f64 |  | dense_complex.cho_factor |
| scifort_linalg_dense | cho_solve |  |  | scifort_complex_cho_solve_matrix_f64 |  | dense_complex_matrix.cho_solve |
| scifort_linalg_dense | cholesky |  |  | scifort_complex_cholesky_f64 |  | dense_complex.cholesky |
| scifort_linalg_dense | lu_factor |  |  | scifort_complex_lu_factor_f64 |  | dense_complex.lu_factor |
| scifort_linalg_dense | lu_solve |  |  | scifort_complex_lu_solve_matrix_f64 |  | dense_complex_matrix.lu_solve |
| scifort_linalg_dense | solve_triangular |  |  | scifort_complex_solve_triangular_matrix_f64 |  | dense_complex_matrix.solve_triangular |
| scifort_linalg_dense_eigen | eigh |  |  | scifort_complex_eigh_f64 |  | hermitian_complex.eigh |
| scifort_linalg_dense_eigen | eigvalsh |  |  | scifort_complex_eigvalsh_f64 |  | hermitian_complex.eigvalsh |
| scifort_linalg_det_inv | det |  |  | scifort_complex_det_f64 |  | det_inv_complex.det |
| scifort_linalg_det_inv | inv |  |  | scifort_complex_inv_f64 |  | det_inv_complex.inv |
| scifort_linalg_dft | dft |  |  | scifort_matrix_dft_dft_f64 |  | matrix_dft.dft |
| scifort_linalg_diagsvd | diagsvd |  |  | scifort_svd_diagonal_c_batch_diagsvd |  | svd_diagonal_c_batch.diagsvd |
| scifort_linalg_estimate_rank | estimate_rank |  |  | scifort_rank_dense_complex_estimate |  | rank_dense_complex.estimate_rank |
| scifort_linalg_estimate_rank | estimate_rank_operator |  |  | scifort_rank_op_real_estimate |  | rank_operator_real.estimate_rank_operator |
| scifort_linalg_estimate_rank | estimate_rank_operator_complex |  |  | scifort_rank_op_complex_estimate |  | rank_operator_complex.estimate_rank_operator_complex |
| scifort_linalg_estimate_rank | rank_complex_matvec |  |  |  |  |  |
| scifort_linalg_estimate_rank | rank_real_matvec |  |  |  |  |  |
| scifort_linalg_expm | expm |  |  | scifort_expm_complex_batch_f64 |  | matrix_methods_complex_batch.expm |
| scifort_linalg_expm_condition | expm_cond |  |  | scifort_expm_condition_complex_expm_cond_f64 |  | matrix_analysis_complex.expm_cond |
| scifort_linalg_expm_frechet | expm_frechet |  |  | scifort_expm_frechet_complex_f64 |  | matrix_methods_complex.expm_frechet |
| scifort_linalg_expm_frechet | expm_frechet_max_order |  |  | scifort_expm_frechet_max_order_i32 |  | matrix_limits.expm_frechet_max_order |
| scifort_linalg_fiedler | fiedler |  |  | scifort_matrix_fiedler_integer_batch_fiedler_i32 |  | matrix_fiedler_integer_batch.fiedler |
| scifort_linalg_funm | funm |  |  | scifort_funm_complex_funm_f64 |  | funm_complex.funm |
| scifort_linalg_funm | funm_real |  |  | scifort_funm_real_funm_real_f64 |  | funm_real.funm_real |
| scifort_linalg_funm | scalar_matrix_derivative |  |  |  |  |  |
| scifort_linalg_funm | scalar_matrix_function |  |  |  |  |  |
| scifort_linalg_general_eigen | eig |  |  | scifort_complex_eig_f64 |  | eig_complex.eig |
| scifort_linalg_general_eigen | eigvals |  |  | scifort_complex_eigvals_f64 |  | eig_complex.eigvals |
| scifort_linalg_generalized_eigen | eig |  |  | scifort_generalized_eig_cc_f64 |  | generalized_eig_cc.eig |
| scifort_linalg_generalized_eigen | eigvals |  |  | scifort_generalized_eigvals_cc_f64 |  | generalized_eig_cc.eigvals |
| scifort_linalg_hadamard | hadamard |  |  | scifort_matrix_hadamard_complex_hadamard_f64 |  | matrix_hadamard_complex.hadamard |
| scifort_linalg_hankel | hankel |  |  | scifort_matrix_hankel_cc_hankel_f64 |  | matrix_hankel_cc.hankel |
| scifort_linalg_helmert | helmert |  |  | scifort_matrix_helmert_helmert_f64 |  | matrix_helmert.helmert |
| scifort_linalg_hessenberg | hessenberg |  |  | scifort_hessenberg_complex_f64 |  | matrix_methods_complex.hessenberg |
| scifort_linalg_hilbert | hilbert |  |  | scifort_matrix_hilbert_real_hilbert_f64 |  | matrix_hilbert_real.hilbert |
| scifort_linalg_hilbert | invhilbert |  |  | scifort_matrix_hilbert_i64_invhilbert_i64 |  | matrix_hilbert_i64.invhilbert |
| scifort_linalg_hilbert | invhilbert_exact_decimal |  |  |  |  |  |
| scifort_linalg_indefinite_solve | ldl_solve |  |  | scifort_indefinite_complex_vector_ldl_solve |  | indefinite_complex_vector.ldl_solve |
| scifort_linalg_indefinite_solve | solve_indefinite |  |  | scifort_indefinite_complex_vector_solve_indefinite |  | indefinite_complex_vector.solve_indefinite |
| scifort_linalg_interpolative | id_to_svd |  |  | scifort_id_fixed_complex_id_to_svd |  | id_fixed_complex.id_to_svd |
| scifort_linalg_interpolative | interp_decomp |  |  | scifort_id_fixed_complex_interp_decomp |  | id_fixed_complex.interp_decomp |
| scifort_linalg_interpolative | reconstruct_interp_matrix |  |  | scifort_id_fixed_complex_reconstruct_interp_matrix |  | id_fixed_complex.reconstruct_interp_matrix |
| scifort_linalg_interpolative | reconstruct_matrix_from_id |  |  | scifort_id_fixed_complex_reconstruct_matrix_from_id |  | id_fixed_complex.reconstruct_matrix_from_id |
| scifort_linalg_interpolative | reconstruct_skel_matrix |  |  | scifort_id_fixed_complex_reconstruct_skel_matrix |  | id_fixed_complex.reconstruct_skel_matrix |
| scifort_linalg_interpolative_random | randomized_interp_decomp |  |  | scifort_id_random_complex_randomized_interp_decomp |  | id_random_complex.randomized_interp_decomp |
| scifort_linalg_interpolative_svd | interpolative_svd |  |  | scifort_id_svd_complex_interpolative_svd |  | id_svd_complex.interpolative_svd |
| scifort_linalg_interpolative_svd_random | randomized_interpolative_svd |  |  | scifort_id_svd_random_complex_randomized_interpolative_svd |  | id_svd_random_complex.randomized_interpolative_svd |
| scifort_linalg_khatri_rao | khatri_rao |  |  | scifort_khatri_rao_c_c_32 |  | khatri_rao_c_c_32.khatri_rao |
| scifort_linalg_ldl | ldl |  |  | scifort_ldl_complex_ldl |  | ldl_complex.ldl |
| scifort_linalg_leslie | leslie |  |  | scifort_matrix_leslie_cc_batch_leslie_f64 |  | matrix_leslie_cc_batch.leslie |
| scifort_linalg_logarithm | fractional_matrix_power |  |  | scifort_logarithm_complex_fractional_matrix_power_f64 |  | matrix_analysis_complex.fractional_matrix_power |
| scifort_linalg_logarithm | fractional_matrix_power_real |  |  | scifort_logarithm_real_fractional_matrix_power_real_f64 |  | matrix_analysis_real.fractional_matrix_power_real |
| scifort_linalg_logarithm | logm |  |  | scifort_logarithm_complex_logm_f64 |  | matrix_analysis_complex.logm |
| scifort_linalg_logarithm | logm_max_order |  |  | scifort_logm_max_order_i32 |  | matrix_limits.logm_max_order |
| scifort_linalg_logarithm | logm_real |  |  | scifort_logarithm_real_logm_real_f64 |  | matrix_analysis_real.logm_real |
| scifort_linalg_lu | lu |  |  | scifort_complex_lu_f64 |  | lu_complex.lu |
| scifort_linalg_lu | lu_indices |  |  | scifort_complex_lu_indices_f64 |  | lu_complex.lu_indices |
| scifort_linalg_lu | lu_permuted |  |  | scifort_complex_lu_permuted_f64 |  | lu_complex.lu_permuted |
| scifort_linalg_matmul_convolution_matrix | matmul_convolution_matrix |  |  | scifort_matrix_mm_conv_cc_matrix_matmul_convolution_matrix_f64 |  | matrix_mm_conv_cc_matrix.matmul_convolution_matrix |
| scifort_linalg_matmul_hankel | matmul_hankel |  |  | scifort_matrix_mm_hankel_cc_matrix_matmul_hankel_f64 |  | matrix_mm_hankel_cc_matrix.matmul_hankel |
| scifort_linalg_matmul_toeplitz | matmul_toeplitz |  |  | scifort_matrix_mm_toeplitz_cc_matrix_matmul_toeplitz_f64 |  | matrix_mm_toeplitz_cc_matrix.matmul_toeplitz |
| scifort_linalg_matrix_equations | matrix_equation_max_unknowns |  |  | scifort_matrix_equation_max_unknowns_i32 |  | matrix_limits.matrix_equation_max_unknowns |
| scifort_linalg_matrix_equations | matrix_equation_schur_max_order |  |  | scifort_matrix_equation_schur_max_order_i32 |  | matrix_limits.matrix_equation_schur_max_order |
| scifort_linalg_matrix_equations | solve_continuous_lyapunov |  |  | scifort_matrix_equations_complex_solve_continuous_lyapunov_f64 |  | matrix_solvers_complex.solve_continuous_lyapunov |
| scifort_linalg_matrix_equations | solve_discrete_lyapunov |  |  | scifort_matrix_equations_complex_solve_discrete_lyapunov_f64 |  | matrix_solvers_complex.solve_discrete_lyapunov |
| scifort_linalg_matrix_equations | solve_sylvester |  |  | scifort_matrix_equations_complex_solve_sylvester_f64 |  | matrix_solvers_complex.solve_sylvester |
| scifort_linalg_matrix_functions | dense_complex_schur |  |  | scifort_matrix_functions_complex_dense_complex_schur_f64 |  | matrix_analysis_complex.dense_complex_schur |
| scifort_linalg_matrix_functions | dense_inverse |  |  | scifort_matrix_functions_complex_dense_inverse_f64 |  | matrix_analysis_complex.dense_inverse |
| scifort_linalg_matrix_functions | matrix_function_max_order |  |  | scifort_matrix_function_max_order_i32 |  | matrix_limits.matrix_function_max_order |
| scifort_linalg_matrix_functions | signm |  |  | scifort_matrix_functions_complex_signm_f64 |  | matrix_analysis_complex.signm |
| scifort_linalg_matrix_functions | sqrtm |  |  | scifort_matrix_functions_complex_sqrtm_f64 |  | matrix_analysis_complex.sqrtm |
| scifort_linalg_matrix_functions | sqrtm_real |  |  | scifort_matrix_functions_real_sqrtm_real_f64 |  | matrix_analysis_real.sqrtm_real |
| scifort_linalg_ordqz | ordqz |  |  | scifort_ordqz_real_ordqz_f64 |  | ordqz_real.ordqz |
| scifort_linalg_ordqz | ordqz_factors |  |  |  |  |  |
| scifort_linalg_ordqz | ordqz_selector |  |  |  |  |  |
| scifort_linalg_pascal | invpascal |  |  | scifort_matrix_pascal_i64_invpascal_i64 |  | matrix_pascal_i64.invpascal |
| scifort_linalg_pascal | invpascal_exact_decimal |  |  |  |  |  |
| scifort_linalg_pascal | pascal |  |  | scifort_matrix_pascal_i64_pascal_i64 |  | matrix_pascal_i64.pascal |
| scifort_linalg_pascal | pascal_exact_decimal |  |  |  |  |  |
| scifort_linalg_pinvh | pinvh |  |  | scifort_pinvh_complex_batch_f64 |  | matrix_methods_complex_batch.pinvh |
| scifort_linalg_polar | polar |  |  | scifort_polar_complex_f64 |  | matrix_methods_complex.polar |
| scifort_linalg_polar | polar_max_max_dimension |  |  | scifort_polar_max_max_dimension_i32 |  | matrix_limits.polar_max_max_dimension |
| scifort_linalg_polar | polar_max_min_dimension |  |  | scifort_polar_max_min_dimension_i32 |  | matrix_limits.polar_max_min_dimension |
| scifort_linalg_procrustes | orthogonal_procrustes |  |  | scifort_procrustes_cc_orthogonal_procrustes_f64 |  | procrustes_cc.orthogonal_procrustes |
| scifort_linalg_qr | lstsq |  |  | scifort_complex_lstsq_matrix_f64 |  | qr_complex_matrix.lstsq |
| scifort_linalg_qr | qr |  |  | scifort_complex_qr_f64 |  | qr_complex.qr |
| scifort_linalg_qr | qr_factor |  |  | scifort_complex_qr_factor_f64 |  | qr_complex.qr_factor |
| scifort_linalg_qr | qr_solve |  |  | scifort_complex_qr_solve_matrix_f64 |  | qr_complex_matrix.qr_solve |
| scifort_linalg_qr | qr_unpack |  |  | scifort_complex_qr_unpack_f64 |  | qr_complex.qr_unpack |
| scifort_linalg_qr_multiply | qr_apply |  |  | scifort_qr_map_cc_vector_qr_apply |  | qr_map_cc_vector.qr_apply |
| scifort_linalg_qr_multiply | qr_multiply |  |  | scifort_qr_map_cr_vector_qr_multiply |  | qr_map_cr_vector.qr_multiply |
| scifort_linalg_qr_updates | qr_delete |  |  | scifort_qr_edit_complex_vector_qr_delete |  | qr_edit_complex_vector.qr_delete |
| scifort_linalg_qr_updates | qr_insert |  |  | scifort_qr_edit_complex_matrix_qr_insert |  | qr_edit_complex_matrix.qr_insert |
| scifort_linalg_qr_updates | qr_update |  |  | scifort_qr_edit_complex_matrix_qr_update |  | qr_edit_complex_matrix.qr_update |
| scifort_linalg_qz | qz |  |  | scifort_qz_cc_qz_f64 |  | qz_cc.qz |
| scifort_linalg_real_qz | real_qz |  |  | scifort_qz_real_real_qz_f64 |  | qz_real.real_qz |
| scifort_linalg_real_qz | real_qz_check |  |  | scifort_qz_real_real_qz_check_f64 |  | qz_real.real_qz_check |
| scifort_linalg_real_qz | real_qz_eigenvalues |  |  | scifort_qz_real_real_qz_eigenvalues_f64 |  | qz_real.real_qz_eigenvalues |
| scifort_linalg_riccati | riccati_max_states |  |  | scifort_riccati_max_states_i32 |  | matrix_limits.riccati_max_states |
| scifort_linalg_riccati | solve_continuous_are |  |  | scifort_riccati_complex_solve_continuous_are_f64 |  | matrix_solvers_complex.solve_continuous_are |
| scifort_linalg_riccati | solve_discrete_are |  |  | scifort_riccati_complex_solve_discrete_are_f64 |  | matrix_solvers_complex.solve_discrete_are |
| scifort_linalg_rq | rq |  |  | scifort_rq_complex_batch_rq |  | rq_complex_batch.rq |
| scifort_linalg_rq | rq_r |  |  | scifort_rq_complex_batch_rq_r |  | rq_complex_batch.rq_r |
| scifort_linalg_schur | rsf2csf |  |  | scifort_schur_real_rsf2csf_f64 |  | schur_real.rsf2csf |
| scifort_linalg_schur | schur |  |  | scifort_schur_complex_schur_f64 |  | schur_complex.schur |
| scifort_linalg_schur | schur_selector |  |  |  |  |  |
| scifort_linalg_spectral_norm | estimate_spectral_norm |  |  | scifort_spectral_dense_complex_norm |  | spectral_dense_complex.estimate_spectral_norm |
| scifort_linalg_spectral_norm | estimate_spectral_norm_diff |  |  | scifort_spectral_dense_complex_norm_diff |  | spectral_dense_complex.estimate_spectral_norm_diff |
| scifort_linalg_spectral_norm | estimate_spectral_norm_diff_operator |  |  | scifort_spectral_op_real_norm_diff |  | spectral_operator_real.estimate_spectral_norm_diff_operator |
| scifort_linalg_spectral_norm | estimate_spectral_norm_diff_operator_complex |  |  | scifort_spectral_op_complex_norm_diff |  | spectral_operator_complex.estimate_spectral_norm_diff_operator_complex |
| scifort_linalg_spectral_norm | estimate_spectral_norm_operator |  |  | scifort_spectral_op_real_norm |  | spectral_operator_real.estimate_spectral_norm_operator |
| scifort_linalg_spectral_norm | estimate_spectral_norm_operator_complex |  |  | scifort_spectral_op_complex_norm |  | spectral_operator_complex.estimate_spectral_norm_operator_complex |
| scifort_linalg_spectral_norm | spectral_complex_matvec |  |  |  |  |  |
| scifort_linalg_spectral_norm | spectral_real_matvec |  |  |  |  |  |
| scifort_linalg_structure | bandwidth |  |  | scifort_matrix_inspect_c_batch_bandwidth |  | matrix_inspect_c_batch.bandwidth |
| scifort_linalg_structure | ishermitian |  |  | scifort_matrix_inspect_c_batch_ishermitian |  | matrix_inspect_c_batch.ishermitian |
| scifort_linalg_structure | issymmetric |  |  | scifort_matrix_inspect_c_batch_issymmetric |  | matrix_inspect_c_batch.issymmetric |
| scifort_linalg_svd | cond2 |  |  | scifort_complex_cond2_f64 |  | svd_complex.cond2 |
| scifort_linalg_svd | diagsvd |  |  | scifort_diagsvd_f64 |  | svd_real.diagsvd |
| scifort_linalg_svd | matrix_rank |  |  | scifort_complex_matrix_rank_f64 |  | svd_complex.matrix_rank |
| scifort_linalg_svd | pinv |  |  | scifort_complex_pinv_f64 |  | svd_complex.pinv |
| scifort_linalg_svd | svd |  |  | scifort_complex_svd_f64 |  | svd_complex.svd |
| scifort_linalg_svd | svd_lstsq |  |  | scifort_complex_svd_lstsq_f64 |  | svd_complex.svd_lstsq |
| scifort_linalg_svd | svdvals |  |  | scifort_complex_svdvals_f64 |  | svd_complex.svdvals |
| scifort_linalg_toeplitz | solve_toeplitz |  |  | scifort_toeplitz_cc_matrix_solve_toeplitz_f64 |  | toeplitz_cc_matrix.solve_toeplitz |
| scifort_linalg_toeplitz | toeplitz |  |  | scifort_toeplitz_cc_toeplitz_f64 |  | toeplitz_cc.toeplitz |
| scifort_linalg_trigonometric | coshm |  |  | scifort_trigonometric_complex_coshm_f64 |  | matrix_trig_complex.coshm |
| scifort_linalg_trigonometric | cosm |  |  | scifort_trigonometric_complex_cosm_f64 |  | matrix_trig_complex.cosm |
| scifort_linalg_trigonometric | sinhm |  |  | scifort_trigonometric_complex_sinhm_f64 |  | matrix_trig_complex.sinhm |
| scifort_linalg_trigonometric | sinm |  |  | scifort_trigonometric_complex_sinm_f64 |  | matrix_trig_complex.sinm |
| scifort_linalg_trigonometric | tanhm |  |  | scifort_trigonometric_complex_tanhm_f64 |  | matrix_trig_complex.tanhm |
| scifort_linalg_trigonometric | tanm |  |  | scifort_trigonometric_complex_tanm_f64 |  | matrix_trig_complex.tanm |
| scifort_loggamma_probability_bridge | loggamma_cdf | scifort_loggamma_cdf_f64 | scifort_loggamma_cdf_vec_f64 |  | scifort_loggamma_cdf_elementwise_f64 | loggamma.cdf |
| scifort_loggamma_probability_bridge | loggamma_isf | scifort_loggamma_isf_f64 | scifort_loggamma_isf_vec_f64 |  | scifort_loggamma_isf_elementwise_f64 | loggamma.isf |
| scifort_loggamma_probability_bridge | loggamma_logcdf | scifort_loggamma_logcdf_f64 | scifort_loggamma_logcdf_vec_f64 |  | scifort_loggamma_logcdf_elementwise_f64 | loggamma.logcdf |
| scifort_loggamma_probability_bridge | loggamma_logpdf | scifort_loggamma_logpdf_f64 | scifort_loggamma_logpdf_vec_f64 |  | scifort_loggamma_logpdf_elementwise_f64 | loggamma.logpdf |
| scifort_loggamma_probability_bridge | loggamma_logsf | scifort_loggamma_logsf_f64 | scifort_loggamma_logsf_vec_f64 |  | scifort_loggamma_logsf_elementwise_f64 | loggamma.logsf |
| scifort_loggamma_probability_bridge | loggamma_pdf | scifort_loggamma_pdf_f64 | scifort_loggamma_pdf_vec_f64 |  | scifort_loggamma_pdf_elementwise_f64 | loggamma.pdf |
| scifort_loggamma_probability_bridge | loggamma_ppf | scifort_loggamma_ppf_f64 | scifort_loggamma_ppf_vec_f64 |  | scifort_loggamma_ppf_elementwise_f64 | loggamma.ppf |
| scifort_loggamma_probability_bridge | loggamma_sf | scifort_loggamma_sf_f64 | scifort_loggamma_sf_vec_f64 |  | scifort_loggamma_sf_elementwise_f64 | loggamma.sf |
| scifort_logistic | logistic_cdf | scifort_logistic_cdf_f64 | scifort_logistic_cdf_vec_f64 |  | scifort_logistic_cdf_elementwise_f64 | logistic.cdf |
| scifort_logistic | logistic_isf | scifort_logistic_isf_f64 | scifort_logistic_isf_vec_f64 |  | scifort_logistic_isf_elementwise_f64 | logistic.isf |
| scifort_logistic | logistic_logcdf | scifort_logistic_logcdf_f64 | scifort_logistic_logcdf_vec_f64 |  | scifort_logistic_logcdf_elementwise_f64 | logistic.logcdf |
| scifort_logistic | logistic_logpdf | scifort_logistic_logpdf_f64 | scifort_logistic_logpdf_vec_f64 |  | scifort_logistic_logpdf_elementwise_f64 | logistic.logpdf |
| scifort_logistic | logistic_logsf | scifort_logistic_logsf_f64 | scifort_logistic_logsf_vec_f64 |  | scifort_logistic_logsf_elementwise_f64 | logistic.logsf |
| scifort_logistic | logistic_pdf | scifort_logistic_pdf_f64 | scifort_logistic_pdf_vec_f64 |  | scifort_logistic_pdf_elementwise_f64 | logistic.pdf |
| scifort_logistic | logistic_ppf | scifort_logistic_ppf_f64 | scifort_logistic_ppf_vec_f64 |  | scifort_logistic_ppf_elementwise_f64 | logistic.ppf |
| scifort_logistic | logistic_sf | scifort_logistic_sf_f64 | scifort_logistic_sf_vec_f64 |  | scifort_logistic_sf_elementwise_f64 | logistic.sf |
| scifort_loglaplace_probability_bridge | loglaplace_cdf | scifort_loglaplace_cdf_f64 | scifort_loglaplace_cdf_vec_f64 |  | scifort_loglaplace_cdf_elementwise_f64 | loglaplace.cdf |
| scifort_loglaplace_probability_bridge | loglaplace_isf | scifort_loglaplace_isf_f64 | scifort_loglaplace_isf_vec_f64 |  | scifort_loglaplace_isf_elementwise_f64 | loglaplace.isf |
| scifort_loglaplace_probability_bridge | loglaplace_logcdf | scifort_loglaplace_logcdf_f64 | scifort_loglaplace_logcdf_vec_f64 |  | scifort_loglaplace_logcdf_elementwise_f64 | loglaplace.logcdf |
| scifort_loglaplace_probability_bridge | loglaplace_logpdf | scifort_loglaplace_logpdf_f64 | scifort_loglaplace_logpdf_vec_f64 |  | scifort_loglaplace_logpdf_elementwise_f64 | loglaplace.logpdf |
| scifort_loglaplace_probability_bridge | loglaplace_logsf | scifort_loglaplace_logsf_f64 | scifort_loglaplace_logsf_vec_f64 |  | scifort_loglaplace_logsf_elementwise_f64 | loglaplace.logsf |
| scifort_loglaplace_probability_bridge | loglaplace_pdf | scifort_loglaplace_pdf_f64 | scifort_loglaplace_pdf_vec_f64 |  | scifort_loglaplace_pdf_elementwise_f64 | loglaplace.pdf |
| scifort_loglaplace_probability_bridge | loglaplace_ppf | scifort_loglaplace_ppf_f64 | scifort_loglaplace_ppf_vec_f64 |  | scifort_loglaplace_ppf_elementwise_f64 | loglaplace.ppf |
| scifort_loglaplace_probability_bridge | loglaplace_sf | scifort_loglaplace_sf_f64 | scifort_loglaplace_sf_vec_f64 |  | scifort_loglaplace_sf_elementwise_f64 | loglaplace.sf |
| scifort_lognormal | lognormal_cdf | scifort_lognormal_cdf_f64 | scifort_lognormal_cdf_vec_f64 |  | scifort_lognormal_cdf_elementwise_f64 | lognormal.cdf |
| scifort_lognormal | lognormal_isf | scifort_lognormal_isf_f64 | scifort_lognormal_isf_vec_f64 |  | scifort_lognormal_isf_elementwise_f64 | lognormal.isf |
| scifort_lognormal | lognormal_logcdf | scifort_lognormal_logcdf_f64 | scifort_lognormal_logcdf_vec_f64 |  | scifort_lognormal_logcdf_elementwise_f64 | lognormal.logcdf |
| scifort_lognormal | lognormal_logpdf | scifort_lognormal_logpdf_f64 | scifort_lognormal_logpdf_vec_f64 |  | scifort_lognormal_logpdf_elementwise_f64 | lognormal.logpdf |
| scifort_lognormal | lognormal_logsf | scifort_lognormal_logsf_f64 | scifort_lognormal_logsf_vec_f64 |  | scifort_lognormal_logsf_elementwise_f64 | lognormal.logsf |
| scifort_lognormal | lognormal_pdf | scifort_lognormal_pdf_f64 | scifort_lognormal_pdf_vec_f64 |  | scifort_lognormal_pdf_elementwise_f64 | lognormal.pdf |
| scifort_lognormal | lognormal_ppf | scifort_lognormal_ppf_f64 | scifort_lognormal_ppf_vec_f64 |  | scifort_lognormal_ppf_elementwise_f64 | lognormal.ppf |
| scifort_lognormal | lognormal_sf | scifort_lognormal_sf_f64 | scifort_lognormal_sf_vec_f64 |  | scifort_lognormal_sf_elementwise_f64 | lognormal.sf |
| scifort_logrank_bridge | survival_logrank |  |  | scifort_logrank_f64 |  | survival.logrank |
| scifort_logser_probability_bridge | logser_cdf | scifort_logser_cdf_f64 | scifort_logser_cdf_vec_f64 |  | scifort_logser_cdf_elementwise_f64 | logser.cdf |
| scifort_logser_probability_bridge | logser_isf | scifort_logser_isf_f64 | scifort_logser_isf_vec_f64 |  | scifort_logser_isf_elementwise_f64 | logser.isf |
| scifort_logser_probability_bridge | logser_logcdf | scifort_logser_logcdf_f64 | scifort_logser_logcdf_vec_f64 |  | scifort_logser_logcdf_elementwise_f64 | logser.logcdf |
| scifort_logser_probability_bridge | logser_logpmf | scifort_logser_logpmf_f64 | scifort_logser_logpmf_vec_f64 |  | scifort_logser_logpmf_elementwise_f64 | logser.logpmf |
| scifort_logser_probability_bridge | logser_logsf | scifort_logser_logsf_f64 | scifort_logser_logsf_vec_f64 |  | scifort_logser_logsf_elementwise_f64 | logser.logsf |
| scifort_logser_probability_bridge | logser_pmf | scifort_logser_pmf_f64 | scifort_logser_pmf_vec_f64 |  | scifort_logser_pmf_elementwise_f64 | logser.pmf |
| scifort_logser_probability_bridge | logser_ppf | scifort_logser_ppf_f64 | scifort_logser_ppf_vec_f64 |  | scifort_logser_ppf_elementwise_f64 | logser.ppf |
| scifort_logser_probability_bridge | logser_sf | scifort_logser_sf_f64 | scifort_logser_sf_vec_f64 |  | scifort_logser_sf_elementwise_f64 | logser.sf |
| scifort_loguniform_probability_bridge | loguniform_cdf | scifort_loguniform_cdf_f64 | scifort_loguniform_cdf_vec_f64 |  | scifort_loguniform_cdf_elementwise_f64 | loguniform.cdf |
| scifort_loguniform_probability_bridge | loguniform_isf | scifort_loguniform_isf_f64 | scifort_loguniform_isf_vec_f64 |  | scifort_loguniform_isf_elementwise_f64 | loguniform.isf |
| scifort_loguniform_probability_bridge | loguniform_logcdf | scifort_loguniform_logcdf_f64 | scifort_loguniform_logcdf_vec_f64 |  | scifort_loguniform_logcdf_elementwise_f64 | loguniform.logcdf |
| scifort_loguniform_probability_bridge | loguniform_logpdf | scifort_loguniform_logpdf_f64 | scifort_loguniform_logpdf_vec_f64 |  | scifort_loguniform_logpdf_elementwise_f64 | loguniform.logpdf |
| scifort_loguniform_probability_bridge | loguniform_logsf | scifort_loguniform_logsf_f64 | scifort_loguniform_logsf_vec_f64 |  | scifort_loguniform_logsf_elementwise_f64 | loguniform.logsf |
| scifort_loguniform_probability_bridge | loguniform_pdf | scifort_loguniform_pdf_f64 | scifort_loguniform_pdf_vec_f64 |  | scifort_loguniform_pdf_elementwise_f64 | loguniform.pdf |
| scifort_loguniform_probability_bridge | loguniform_ppf | scifort_loguniform_ppf_f64 | scifort_loguniform_ppf_vec_f64 |  | scifort_loguniform_ppf_elementwise_f64 | loguniform.ppf |
| scifort_loguniform_probability_bridge | loguniform_sf | scifort_loguniform_sf_f64 | scifort_loguniform_sf_vec_f64 |  | scifort_loguniform_sf_elementwise_f64 | loguniform.sf |
| scifort_lomax_probability_bridge | lomax_cdf | scifort_lomax_cdf_f64 | scifort_lomax_cdf_vec_f64 |  | scifort_lomax_cdf_elementwise_f64 | lomax.cdf |
| scifort_lomax_probability_bridge | lomax_isf | scifort_lomax_isf_f64 | scifort_lomax_isf_vec_f64 |  | scifort_lomax_isf_elementwise_f64 | lomax.isf |
| scifort_lomax_probability_bridge | lomax_logcdf | scifort_lomax_logcdf_f64 | scifort_lomax_logcdf_vec_f64 |  | scifort_lomax_logcdf_elementwise_f64 | lomax.logcdf |
| scifort_lomax_probability_bridge | lomax_logpdf | scifort_lomax_logpdf_f64 | scifort_lomax_logpdf_vec_f64 |  | scifort_lomax_logpdf_elementwise_f64 | lomax.logpdf |
| scifort_lomax_probability_bridge | lomax_logsf | scifort_lomax_logsf_f64 | scifort_lomax_logsf_vec_f64 |  | scifort_lomax_logsf_elementwise_f64 | lomax.logsf |
| scifort_lomax_probability_bridge | lomax_pdf | scifort_lomax_pdf_f64 | scifort_lomax_pdf_vec_f64 |  | scifort_lomax_pdf_elementwise_f64 | lomax.pdf |
| scifort_lomax_probability_bridge | lomax_ppf | scifort_lomax_ppf_f64 | scifort_lomax_ppf_vec_f64 |  | scifort_lomax_ppf_elementwise_f64 | lomax.ppf |
| scifort_lomax_probability_bridge | lomax_sf | scifort_lomax_sf_f64 | scifort_lomax_sf_vec_f64 |  | scifort_lomax_sf_elementwise_f64 | lomax.sf |
| scifort_lti_model_ownership | continuous_create |  |  | scifort_lti_model_continuous_create |  | lti_model_ownership.continuous_create |
| scifort_lti_model_ownership | continuous_destroy |  |  | scifort_lti_model_continuous_destroy |  | lti_model_ownership.continuous_destroy |
| scifort_lti_model_ownership | discrete_create |  |  | scifort_lti_model_discrete_create |  | lti_model_ownership.discrete_create |
| scifort_lti_model_ownership | discrete_destroy |  |  | scifort_lti_model_discrete_destroy |  | lti_model_ownership.discrete_destroy |
| scifort_lti_model_ownership | fb_owned_box_continuous |  |  |  |  |  |
| scifort_lti_model_ownership | fb_owned_box_discrete |  |  |  |  |  |
| scifort_lti_model_ownership | fb_owned_type_continuous |  |  |  |  |  |
| scifort_lti_model_ownership | fb_owned_type_discrete |  |  |  |  |  |
| scifort_mathieu_values_bridge | values_mathieu_a |  |  | scifort_mathieu_a_f64 |  | mathieu_values.mathieu_a |
| scifort_mathieu_values_bridge | values_mathieu_a_array |  |  | scifort_mathieu_a_array_f64 |  | mathieu_values.mathieu_a_array |
| scifort_mathieu_values_bridge | values_mathieu_b |  |  | scifort_mathieu_b_f64 |  | mathieu_values.mathieu_b |
| scifort_mathieu_values_bridge | values_mathieu_b_array |  |  | scifort_mathieu_b_array_f64 |  | mathieu_values.mathieu_b_array |
| scifort_mathieu_values_bridge | values_mathieu_cem |  |  | scifort_mathieu_cem_f64 |  | mathieu_values.mathieu_cem |
| scifort_mathieu_values_bridge | values_mathieu_cem_array |  |  | scifort_mathieu_cem_array_f64 |  | mathieu_values.mathieu_cem_array |
| scifort_mathieu_values_bridge | values_mathieu_even_coef |  |  | scifort_mathieu_even_coef_f64 |  | mathieu_values.mathieu_even_coef |
| scifort_mathieu_values_bridge | values_mathieu_modcem1 |  |  | scifort_mathieu_modcem1_f64 |  | mathieu_values.mathieu_modcem1 |
| scifort_mathieu_values_bridge | values_mathieu_modcem1_array |  |  | scifort_mathieu_modcem1_array_f64 |  | mathieu_values.mathieu_modcem1_array |
| scifort_mathieu_values_bridge | values_mathieu_modcem2 |  |  | scifort_mathieu_modcem2_f64 |  | mathieu_values.mathieu_modcem2 |
| scifort_mathieu_values_bridge | values_mathieu_modcem2_array |  |  | scifort_mathieu_modcem2_array_f64 |  | mathieu_values.mathieu_modcem2_array |
| scifort_mathieu_values_bridge | values_mathieu_modsem1 |  |  | scifort_mathieu_modsem1_f64 |  | mathieu_values.mathieu_modsem1 |
| scifort_mathieu_values_bridge | values_mathieu_modsem1_array |  |  | scifort_mathieu_modsem1_array_f64 |  | mathieu_values.mathieu_modsem1_array |
| scifort_mathieu_values_bridge | values_mathieu_modsem2 |  |  | scifort_mathieu_modsem2_f64 |  | mathieu_values.mathieu_modsem2 |
| scifort_mathieu_values_bridge | values_mathieu_modsem2_array |  |  | scifort_mathieu_modsem2_array_f64 |  | mathieu_values.mathieu_modsem2_array |
| scifort_mathieu_values_bridge | values_mathieu_odd_coef |  |  | scifort_mathieu_odd_coef_f64 |  | mathieu_values.mathieu_odd_coef |
| scifort_mathieu_values_bridge | values_mathieu_sem |  |  | scifort_mathieu_sem_f64 |  | mathieu_values.mathieu_sem |
| scifort_mathieu_values_bridge | values_mathieu_sem_array |  |  | scifort_mathieu_sem_array_f64 |  | mathieu_values.mathieu_sem_array |
| scifort_matrix_distribution_helpers | invert_lower |  |  | scifort_invert_lower_f64 |  | linalg.invert_lower |
| scifort_matrix_distribution_helpers | log_multivariate_gamma |  |  |  |  |  |
| scifort_matrix_distribution_helpers | matrix_status_invalid_parameter |  |  |  |  |  |
| scifort_matrix_distribution_helpers | matrix_status_invalid_shape |  |  |  |  |  |
| scifort_matrix_distribution_helpers | matrix_status_not_positive_definite |  |  |  |  |  |
| scifort_matrix_distribution_helpers | matrix_status_success |  |  |  |  |  |
| scifort_matrix_distribution_helpers | multivariate_digamma_sum |  |  |  |  |  |
| scifort_matrix_distribution_helpers | solve_lower_matrix |  |  | scifort_solve_lower_matrix_f64 |  | linalg.solve_lower_matrix |
| scifort_matrix_distribution_helpers | solve_spd_matrix |  |  | scifort_solve_spd_matrix_f64 |  | linalg.solve_spd_matrix |
| scifort_matrix_distribution_helpers | spd_factor |  |  | scifort_spd_factor_f64 |  | linalg.spd_factor |
| scifort_matrix_normal | matrix_normal_entropy |  |  | scifort_matrix_normal_entropy_f64 |  | matrix_normal.entropy |
| scifort_matrix_normal | matrix_normal_logpdf |  |  | scifort_matrix_normal_logpdf_f64 |  | matrix_normal.logpdf |
| scifort_matrix_normal | matrix_normal_pdf |  |  | scifort_matrix_normal_pdf_f64 |  | matrix_normal.pdf |
| scifort_matrix_normal | matrix_normal_rvs |  |  |  |  |  |
| scifort_matrix_normal | matrix_normal_rvs_array |  |  | scifort_matrix_normal_rvs_array_f64 |  | matrix_normal.rvs_array |
| scifort_matrix_normal | matrix_normal_status_invalid_parameter |  |  |  |  |  |
| scifort_matrix_normal | matrix_normal_status_invalid_shape |  |  |  |  |  |
| scifort_matrix_normal | matrix_normal_status_linalg_failure |  |  |  |  |  |
| scifort_matrix_normal | matrix_normal_status_success |  |  |  |  |  |
| scifort_matrix_summary_batch_bridge | summary_invwishart_entropy |  |  | scifort_invwishart_entropy_batch_f64 |  | summary_batch.invwishart_entropy |
| scifort_matrix_summary_batch_bridge | summary_invwishart_mean |  |  | scifort_invwishart_mean_batch_f64 |  | summary_batch.invwishart_mean |
| scifort_matrix_summary_batch_bridge | summary_invwishart_mode |  |  | scifort_invwishart_mode_batch_f64 |  | summary_batch.invwishart_mode |
| scifort_matrix_summary_batch_bridge | summary_invwishart_var |  |  | scifort_invwishart_var_batch_f64 |  | summary_batch.invwishart_var |
| scifort_matrix_summary_batch_bridge | summary_matrix_normal_entropy |  |  | scifort_matrix_normal_entropy_batch_f64 |  | summary_batch.matrix_normal_entropy |
| scifort_matrix_summary_batch_bridge | summary_multivariate_normal_entropy |  |  | scifort_multivariate_normal_entropy_batch_f64 |  | summary_batch.multivariate_normal_entropy |
| scifort_matrix_summary_batch_bridge | summary_multivariate_t_entropy |  |  | scifort_multivariate_t_entropy_batch_f64 |  | summary_batch.multivariate_t_entropy |
| scifort_matrix_summary_batch_bridge | summary_wishart_entropy |  |  | scifort_wishart_entropy_batch_f64 |  | summary_batch.wishart_entropy |
| scifort_matrix_summary_batch_bridge | summary_wishart_mean |  |  | scifort_wishart_mean_batch_f64 |  | summary_batch.wishart_mean |
| scifort_matrix_summary_batch_bridge | summary_wishart_mode |  |  | scifort_wishart_mode_batch_f64 |  | summary_batch.wishart_mode |
| scifort_matrix_summary_batch_bridge | summary_wishart_var |  |  | scifort_wishart_var_batch_f64 |  | summary_batch.wishart_var |
| scifort_matrix_t | matrix_t_logpdf |  |  | scifort_matrix_t_logpdf_f64 |  | matrix_t.logpdf |
| scifort_matrix_t | matrix_t_pdf |  |  | scifort_matrix_t_pdf_f64 |  | matrix_t.pdf |
| scifort_matrix_t | matrix_t_rvs |  |  |  |  |  |
| scifort_matrix_t | matrix_t_rvs_array |  |  | scifort_matrix_t_rvs_array_f64 |  | matrix_t.rvs_array |
| scifort_matrix_t | matrix_t_status_invalid_parameter |  |  |  |  |  |
| scifort_matrix_t | matrix_t_status_invalid_shape |  |  |  |  |  |
| scifort_matrix_t | matrix_t_status_linalg_failure |  |  |  |  |  |
| scifort_matrix_t | matrix_t_status_success |  |  |  |  |  |
| scifort_maxwell_probability_bridge | maxwell_cdf | scifort_maxwell_cdf_f64 | scifort_maxwell_cdf_vec_f64 |  | scifort_maxwell_cdf_elementwise_f64 | maxwell.cdf |
| scifort_maxwell_probability_bridge | maxwell_isf | scifort_maxwell_isf_f64 | scifort_maxwell_isf_vec_f64 |  | scifort_maxwell_isf_elementwise_f64 | maxwell.isf |
| scifort_maxwell_probability_bridge | maxwell_logcdf | scifort_maxwell_logcdf_f64 | scifort_maxwell_logcdf_vec_f64 |  | scifort_maxwell_logcdf_elementwise_f64 | maxwell.logcdf |
| scifort_maxwell_probability_bridge | maxwell_logpdf | scifort_maxwell_logpdf_f64 | scifort_maxwell_logpdf_vec_f64 |  | scifort_maxwell_logpdf_elementwise_f64 | maxwell.logpdf |
| scifort_maxwell_probability_bridge | maxwell_logsf | scifort_maxwell_logsf_f64 | scifort_maxwell_logsf_vec_f64 |  | scifort_maxwell_logsf_elementwise_f64 | maxwell.logsf |
| scifort_maxwell_probability_bridge | maxwell_pdf | scifort_maxwell_pdf_f64 | scifort_maxwell_pdf_vec_f64 |  | scifort_maxwell_pdf_elementwise_f64 | maxwell.pdf |
| scifort_maxwell_probability_bridge | maxwell_ppf | scifort_maxwell_ppf_f64 | scifort_maxwell_ppf_vec_f64 |  | scifort_maxwell_ppf_elementwise_f64 | maxwell.ppf |
| scifort_maxwell_probability_bridge | maxwell_sf | scifort_maxwell_sf_f64 | scifort_maxwell_sf_vec_f64 |  | scifort_maxwell_sf_elementwise_f64 | maxwell.sf |
| scifort_mielke_probability_bridge | mielke_cdf | scifort_mielke_cdf_f64 | scifort_mielke_cdf_vec_f64 |  | scifort_mielke_cdf_elementwise_f64 | mielke.cdf |
| scifort_mielke_probability_bridge | mielke_isf | scifort_mielke_isf_f64 | scifort_mielke_isf_vec_f64 |  | scifort_mielke_isf_elementwise_f64 | mielke.isf |
| scifort_mielke_probability_bridge | mielke_logcdf | scifort_mielke_logcdf_f64 | scifort_mielke_logcdf_vec_f64 |  | scifort_mielke_logcdf_elementwise_f64 | mielke.logcdf |
| scifort_mielke_probability_bridge | mielke_logpdf | scifort_mielke_logpdf_f64 | scifort_mielke_logpdf_vec_f64 |  | scifort_mielke_logpdf_elementwise_f64 | mielke.logpdf |
| scifort_mielke_probability_bridge | mielke_logsf | scifort_mielke_logsf_f64 | scifort_mielke_logsf_vec_f64 |  | scifort_mielke_logsf_elementwise_f64 | mielke.logsf |
| scifort_mielke_probability_bridge | mielke_pdf | scifort_mielke_pdf_f64 | scifort_mielke_pdf_vec_f64 |  | scifort_mielke_pdf_elementwise_f64 | mielke.pdf |
| scifort_mielke_probability_bridge | mielke_ppf | scifort_mielke_ppf_f64 | scifort_mielke_ppf_vec_f64 |  | scifort_mielke_ppf_elementwise_f64 | mielke.ppf |
| scifort_mielke_probability_bridge | mielke_sf | scifort_mielke_sf_f64 | scifort_mielke_sf_vec_f64 |  | scifort_mielke_sf_elementwise_f64 | mielke.sf |
| scifort_moyal_probability_bridge | moyal_cdf | scifort_moyal_cdf_f64 | scifort_moyal_cdf_vec_f64 |  | scifort_moyal_cdf_elementwise_f64 | moyal.cdf |
| scifort_moyal_probability_bridge | moyal_isf | scifort_moyal_isf_f64 | scifort_moyal_isf_vec_f64 |  | scifort_moyal_isf_elementwise_f64 | moyal.isf |
| scifort_moyal_probability_bridge | moyal_logcdf | scifort_moyal_logcdf_f64 | scifort_moyal_logcdf_vec_f64 |  | scifort_moyal_logcdf_elementwise_f64 | moyal.logcdf |
| scifort_moyal_probability_bridge | moyal_logpdf | scifort_moyal_logpdf_f64 | scifort_moyal_logpdf_vec_f64 |  | scifort_moyal_logpdf_elementwise_f64 | moyal.logpdf |
| scifort_moyal_probability_bridge | moyal_logsf | scifort_moyal_logsf_f64 | scifort_moyal_logsf_vec_f64 |  | scifort_moyal_logsf_elementwise_f64 | moyal.logsf |
| scifort_moyal_probability_bridge | moyal_pdf | scifort_moyal_pdf_f64 | scifort_moyal_pdf_vec_f64 |  | scifort_moyal_pdf_elementwise_f64 | moyal.pdf |
| scifort_moyal_probability_bridge | moyal_ppf | scifort_moyal_ppf_f64 | scifort_moyal_ppf_vec_f64 |  | scifort_moyal_ppf_elementwise_f64 | moyal.ppf |
| scifort_moyal_probability_bridge | moyal_sf | scifort_moyal_sf_f64 | scifort_moyal_sf_vec_f64 |  | scifort_moyal_sf_elementwise_f64 | moyal.sf |
| scifort_multidimensional_integration_bridge | integration_cubature |  |  | scifort_cubature_f64 |  | multidimensional_integration.cubature |
| scifort_multidimensional_integration_bridge | integration_cubature_vec |  |  | scifort_cubature_vec_f64 |  | multidimensional_integration.cubature_vec |
| scifort_multidimensional_integration_bridge | integration_qmc_quad |  |  | scifort_qmc_quad_f64 |  | multidimensional_integration.qmc_quad |
| scifort_multidimensional_integration_bridge | integration_tanhsinh |  |  | scifort_tanhsinh_f64 |  | multidimensional_integration.tanhsinh |
| scifort_multinomial | multinomial_cov |  |  | scifort_multinomial_cov_f64 |  | multinomial.cov |
| scifort_multinomial | multinomial_entropy |  |  | scifort_multinomial_entropy_f64 |  | multinomial.entropy |
| scifort_multinomial | multinomial_logpmf |  |  | scifort_multinomial_logpmf_f64 |  | multinomial.logpmf |
| scifort_multinomial | multinomial_mean |  |  | scifort_multinomial_mean_f64 |  | multinomial.mean |
| scifort_multinomial | multinomial_pmf |  |  | scifort_multinomial_pmf_f64 |  | multinomial.pmf |
| scifort_multinomial | multinomial_rvs |  |  |  |  |  |
| scifort_multinomial | multinomial_rvs_array |  |  | scifort_multinomial_rvs_array_i32 |  | multinomial.rvs_array |
| scifort_multinomial | multinomial_status_invalid_parameter |  |  |  |  |  |
| scifort_multinomial | multinomial_status_invalid_shape |  |  |  |  |  |
| scifort_multinomial | multinomial_status_success |  |  |  |  |  |
| scifort_multiple_comparisons_bridge | slices_alexandergovern |  |  | scifort_alexandergovern_slices_f64 |  | multiple_comparisons_slices.alexandergovern |
| scifort_multiple_comparisons_bridge | slices_dunnett |  |  | scifort_dunnett_slices_f64 |  | multiple_comparisons_slices.dunnett |
| scifort_multiple_comparisons_bridge | slices_dunnett_confidence_interval |  |  | scifort_dunnett_confidence_interval_slices_f64 |  | multiple_comparisons_slices.dunnett_confidence_interval |
| scifort_multiple_comparisons_bridge | slices_poisson_means_test |  |  | scifort_poisson_means_test_slices_f64 |  | multiple_comparisons_slices.poisson_means_test |
| scifort_multiple_comparisons_bridge | slices_tukey_hsd |  |  | scifort_tukey_hsd_slices_f64 |  | multiple_comparisons_slices.tukey_hsd |
| scifort_multiple_comparisons_bridge | slices_tukey_hsd_confidence_interval |  |  | scifort_tukey_hsd_confidence_interval_slices_f64 |  | multiple_comparisons_slices.tukey_hsd_confidence_interval |
| scifort_multivariate_hypergeom | multivariate_hypergeom_cov |  |  | scifort_multivariate_hypergeom_cov_f64 |  | multivariate_hypergeom.cov |
| scifort_multivariate_hypergeom | multivariate_hypergeom_logpmf |  |  | scifort_multivariate_hypergeom_logpmf_f64 |  | multivariate_hypergeom.logpmf |
| scifort_multivariate_hypergeom | multivariate_hypergeom_mean |  |  | scifort_multivariate_hypergeom_mean_f64 |  | multivariate_hypergeom.mean |
| scifort_multivariate_hypergeom | multivariate_hypergeom_pmf |  |  | scifort_multivariate_hypergeom_pmf_f64 |  | multivariate_hypergeom.pmf |
| scifort_multivariate_hypergeom | multivariate_hypergeom_rvs |  |  |  |  |  |
| scifort_multivariate_hypergeom | multivariate_hypergeom_rvs_array |  |  | scifort_multivariate_hypergeom_rvs_array_i32 |  | multivariate_hypergeom.rvs_array |
| scifort_multivariate_hypergeom | multivariate_hypergeom_status_invalid_parameter |  |  |  |  |  |
| scifort_multivariate_hypergeom | multivariate_hypergeom_status_invalid_shape |  |  |  |  |  |
| scifort_multivariate_hypergeom | multivariate_hypergeom_status_success |  |  |  |  |  |
| scifort_multivariate_hypergeom | multivariate_hypergeom_var |  |  | scifort_multivariate_hypergeom_var_f64 |  | multivariate_hypergeom.var |
| scifort_multivariate_normal | multivariate_normal_cdf |  |  | scifort_multivariate_normal_cdf_f64 |  | multivariate_normal.cdf |
| scifort_multivariate_normal | multivariate_normal_entropy |  |  | scifort_multivariate_normal_entropy_f64 |  | multivariate_normal.entropy |
| scifort_multivariate_normal | multivariate_normal_fit |  |  | scifort_multivariate_normal_fit_f64 |  | multivariate_normal.fit |
| scifort_multivariate_normal | multivariate_normal_logcdf |  |  | scifort_multivariate_normal_logcdf_f64 |  | multivariate_normal.logcdf |
| scifort_multivariate_normal | multivariate_normal_logpdf |  |  | scifort_multivariate_normal_logpdf_f64 |  | multivariate_normal.logpdf |
| scifort_multivariate_normal | multivariate_normal_marginal |  |  | scifort_multivariate_normal_marginal_f64 |  | multivariate_normal.marginal |
| scifort_multivariate_normal | multivariate_normal_pdf |  |  | scifort_multivariate_normal_pdf_f64 |  | multivariate_normal.pdf |
| scifort_multivariate_normal | multivariate_normal_rvs |  |  |  |  |  |
| scifort_multivariate_normal | multivariate_normal_rvs_array |  |  | scifort_multivariate_normal_rvs_array_f64 |  | multivariate_normal.rvs_array |
| scifort_multivariate_normal | multivariate_status_invalid_parameter |  |  |  |  |  |
| scifort_multivariate_normal | multivariate_status_invalid_shape |  |  |  |  |  |
| scifort_multivariate_normal | multivariate_status_linalg_failure |  |  |  |  |  |
| scifort_multivariate_normal | multivariate_status_success |  |  |  |  |  |
| scifort_multivariate_parameters_batch_bridge | normal_fit |  |  | scifort_multivariate_normal_fit_batch_f64 |  | multivariate_parameters_batch.normal_fit |
| scifort_multivariate_parameters_batch_bridge | normal_marginal |  |  | scifort_multivariate_normal_marginal_batch_f64 |  | multivariate_parameters_batch.normal_marginal |
| scifort_multivariate_parameters_batch_bridge | t_marginal |  |  | scifort_multivariate_t_marginal_batch_f64 |  | multivariate_parameters_batch.t_marginal |
| scifort_multivariate_probability_batch_bridge | normal_box |  |  | scifort_multivariate_normal_box_batch_f64 |  | multivariate_probability_batch.normal_box |
| scifort_multivariate_probability_batch_bridge | normal_cdf |  |  | scifort_multivariate_normal_cdf_batch_f64 |  | multivariate_probability_batch.normal_cdf |
| scifort_multivariate_probability_batch_bridge | normal_logcdf |  |  | scifort_multivariate_normal_logcdf_batch_f64 |  | multivariate_probability_batch.normal_logcdf |
| scifort_multivariate_probability_batch_bridge | t_box |  |  | scifort_multivariate_t_box_batch_f64 |  | multivariate_probability_batch.t_box |
| scifort_multivariate_probability_batch_bridge | t_cdf |  |  | scifort_multivariate_t_cdf_batch_f64 |  | multivariate_probability_batch.t_cdf |
| scifort_multivariate_sampling_batch_bridge | sample_dirichlet |  |  | scifort_dirichlet_rvs_batch_f64 |  | multivariate_sampling_batch.dirichlet |
| scifort_multivariate_sampling_batch_bridge | sample_invwishart |  |  | scifort_invwishart_rvs_batch_f64 |  | multivariate_sampling_batch.invwishart |
| scifort_multivariate_sampling_batch_bridge | sample_matrix_normal |  |  | scifort_matrix_normal_rvs_batch_f64 |  | multivariate_sampling_batch.matrix_normal |
| scifort_multivariate_sampling_batch_bridge | sample_matrix_t |  |  | scifort_matrix_t_rvs_batch_f64 |  | multivariate_sampling_batch.matrix_t |
| scifort_multivariate_sampling_batch_bridge | sample_multinomial |  |  | scifort_multinomial_rvs_batch_i32 |  | multivariate_sampling_batch.multinomial |
| scifort_multivariate_sampling_batch_bridge | sample_multivariate_hypergeom |  |  | scifort_multivariate_hypergeom_rvs_batch_i32 |  | multivariate_sampling_batch.multivariate_hypergeom |
| scifort_multivariate_sampling_batch_bridge | sample_multivariate_normal |  |  | scifort_multivariate_normal_rvs_batch_f64 |  | multivariate_sampling_batch.multivariate_normal |
| scifort_multivariate_sampling_batch_bridge | sample_multivariate_t |  |  | scifort_multivariate_t_rvs_batch_f64 |  | multivariate_sampling_batch.multivariate_t |
| scifort_multivariate_sampling_batch_bridge | sample_random_table |  |  | scifort_random_table_rvs_batch_i32 |  | multivariate_sampling_batch.random_table |
| scifort_multivariate_sampling_batch_bridge | sample_vonmises_fisher |  |  | scifort_vonmises_fisher_rvs_batch_f64 |  | multivariate_sampling_batch.vonmises_fisher |
| scifort_multivariate_sampling_batch_bridge | sample_wishart |  |  | scifort_wishart_rvs_batch_f64 |  | multivariate_sampling_batch.wishart |
| scifort_multivariate_t | multivariate_t_cdf |  |  | scifort_multivariate_t_cdf_f64 |  | multivariate_t.cdf |
| scifort_multivariate_t | multivariate_t_entropy |  |  | scifort_multivariate_t_entropy_f64 |  | multivariate_t.entropy |
| scifort_multivariate_t | multivariate_t_logpdf |  |  | scifort_multivariate_t_logpdf_f64 |  | multivariate_t.logpdf |
| scifort_multivariate_t | multivariate_t_marginal |  |  | scifort_multivariate_t_marginal_f64 |  | multivariate_t.marginal |
| scifort_multivariate_t | multivariate_t_pdf |  |  | scifort_multivariate_t_pdf_f64 |  | multivariate_t.pdf |
| scifort_multivariate_t | multivariate_t_rvs |  |  |  |  |  |
| scifort_multivariate_t | multivariate_t_rvs_array |  |  | scifort_multivariate_t_rvs_array_f64 |  | multivariate_t.rvs_array |
| scifort_multivariate_t | multivariate_t_status_invalid_parameter |  |  |  |  |  |
| scifort_multivariate_t | multivariate_t_status_invalid_shape |  |  |  |  |  |
| scifort_multivariate_t | multivariate_t_status_linalg_failure |  |  |  |  |  |
| scifort_multivariate_t | multivariate_t_status_success |  |  |  |  |  |
| scifort_nakagami_probability_bridge | nakagami_cdf | scifort_nakagami_cdf_f64 | scifort_nakagami_cdf_vec_f64 |  | scifort_nakagami_cdf_elementwise_f64 | nakagami.cdf |
| scifort_nakagami_probability_bridge | nakagami_isf | scifort_nakagami_isf_f64 | scifort_nakagami_isf_vec_f64 |  | scifort_nakagami_isf_elementwise_f64 | nakagami.isf |
| scifort_nakagami_probability_bridge | nakagami_logcdf | scifort_nakagami_logcdf_f64 | scifort_nakagami_logcdf_vec_f64 |  | scifort_nakagami_logcdf_elementwise_f64 | nakagami.logcdf |
| scifort_nakagami_probability_bridge | nakagami_logpdf | scifort_nakagami_logpdf_f64 | scifort_nakagami_logpdf_vec_f64 |  | scifort_nakagami_logpdf_elementwise_f64 | nakagami.logpdf |
| scifort_nakagami_probability_bridge | nakagami_logsf | scifort_nakagami_logsf_f64 | scifort_nakagami_logsf_vec_f64 |  | scifort_nakagami_logsf_elementwise_f64 | nakagami.logsf |
| scifort_nakagami_probability_bridge | nakagami_pdf | scifort_nakagami_pdf_f64 | scifort_nakagami_pdf_vec_f64 |  | scifort_nakagami_pdf_elementwise_f64 | nakagami.pdf |
| scifort_nakagami_probability_bridge | nakagami_ppf | scifort_nakagami_ppf_f64 | scifort_nakagami_ppf_vec_f64 |  | scifort_nakagami_ppf_elementwise_f64 | nakagami.ppf |
| scifort_nakagami_probability_bridge | nakagami_sf | scifort_nakagami_sf_f64 | scifort_nakagami_sf_vec_f64 |  | scifort_nakagami_sf_elementwise_f64 | nakagami.sf |
| scifort_ncf_probability_bridge | ncf_cdf | scifort_ncf_cdf_f64 | scifort_ncf_cdf_vec_f64 |  | scifort_ncf_cdf_elementwise_f64 | ncf.cdf |
| scifort_ncf_probability_bridge | ncf_isf | scifort_ncf_isf_f64 | scifort_ncf_isf_vec_f64 |  | scifort_ncf_isf_elementwise_f64 | ncf.isf |
| scifort_ncf_probability_bridge | ncf_logcdf | scifort_ncf_logcdf_f64 | scifort_ncf_logcdf_vec_f64 |  | scifort_ncf_logcdf_elementwise_f64 | ncf.logcdf |
| scifort_ncf_probability_bridge | ncf_logpdf | scifort_ncf_logpdf_f64 | scifort_ncf_logpdf_vec_f64 |  | scifort_ncf_logpdf_elementwise_f64 | ncf.logpdf |
| scifort_ncf_probability_bridge | ncf_logsf | scifort_ncf_logsf_f64 | scifort_ncf_logsf_vec_f64 |  | scifort_ncf_logsf_elementwise_f64 | ncf.logsf |
| scifort_ncf_probability_bridge | ncf_pdf | scifort_ncf_pdf_f64 | scifort_ncf_pdf_vec_f64 |  | scifort_ncf_pdf_elementwise_f64 | ncf.pdf |
| scifort_ncf_probability_bridge | ncf_ppf | scifort_ncf_ppf_f64 | scifort_ncf_ppf_vec_f64 |  | scifort_ncf_ppf_elementwise_f64 | ncf.ppf |
| scifort_ncf_probability_bridge | ncf_sf | scifort_ncf_sf_f64 | scifort_ncf_sf_vec_f64 |  | scifort_ncf_sf_elementwise_f64 | ncf.sf |
| scifort_nchypergeom_fisher_probability_bridge | nchypergeom_fisher_cdf | scifort_nchypergeom_fisher_cdf_f64 | scifort_nchypergeom_fisher_cdf_vec_f64 |  | scifort_nchypergeom_fisher_cdf_elementwise_f64 | nchypergeom_fisher.cdf |
| scifort_nchypergeom_fisher_probability_bridge | nchypergeom_fisher_isf | scifort_nchypergeom_fisher_isf_f64 | scifort_nchypergeom_fisher_isf_vec_f64 |  | scifort_nchypergeom_fisher_isf_elementwise_f64 | nchypergeom_fisher.isf |
| scifort_nchypergeom_fisher_probability_bridge | nchypergeom_fisher_logcdf | scifort_nchypergeom_fisher_logcdf_f64 | scifort_nchypergeom_fisher_logcdf_vec_f64 |  | scifort_nchypergeom_fisher_logcdf_elementwise_f64 | nchypergeom_fisher.logcdf |
| scifort_nchypergeom_fisher_probability_bridge | nchypergeom_fisher_logpmf | scifort_nchypergeom_fisher_logpmf_f64 | scifort_nchypergeom_fisher_logpmf_vec_f64 |  | scifort_nchypergeom_fisher_logpmf_elementwise_f64 | nchypergeom_fisher.logpmf |
| scifort_nchypergeom_fisher_probability_bridge | nchypergeom_fisher_logsf | scifort_nchypergeom_fisher_logsf_f64 | scifort_nchypergeom_fisher_logsf_vec_f64 |  | scifort_nchypergeom_fisher_logsf_elementwise_f64 | nchypergeom_fisher.logsf |
| scifort_nchypergeom_fisher_probability_bridge | nchypergeom_fisher_pmf | scifort_nchypergeom_fisher_pmf_f64 | scifort_nchypergeom_fisher_pmf_vec_f64 |  | scifort_nchypergeom_fisher_pmf_elementwise_f64 | nchypergeom_fisher.pmf |
| scifort_nchypergeom_fisher_probability_bridge | nchypergeom_fisher_ppf | scifort_nchypergeom_fisher_ppf_f64 | scifort_nchypergeom_fisher_ppf_vec_f64 |  | scifort_nchypergeom_fisher_ppf_elementwise_f64 | nchypergeom_fisher.ppf |
| scifort_nchypergeom_fisher_probability_bridge | nchypergeom_fisher_sf | scifort_nchypergeom_fisher_sf_f64 | scifort_nchypergeom_fisher_sf_vec_f64 |  | scifort_nchypergeom_fisher_sf_elementwise_f64 | nchypergeom_fisher.sf |
| scifort_nchypergeom_wallenius_probability_bridge | nchypergeom_wallenius_cdf | scifort_nchypergeom_wallenius_cdf_f64 | scifort_nchypergeom_wallenius_cdf_vec_f64 |  | scifort_nchypergeom_wallenius_cdf_elementwise_f64 | nchypergeom_wallenius.cdf |
| scifort_nchypergeom_wallenius_probability_bridge | nchypergeom_wallenius_isf | scifort_nchypergeom_wallenius_isf_f64 | scifort_nchypergeom_wallenius_isf_vec_f64 |  | scifort_nchypergeom_wallenius_isf_elementwise_f64 | nchypergeom_wallenius.isf |
| scifort_nchypergeom_wallenius_probability_bridge | nchypergeom_wallenius_logcdf | scifort_nchypergeom_wallenius_logcdf_f64 | scifort_nchypergeom_wallenius_logcdf_vec_f64 |  | scifort_nchypergeom_wallenius_logcdf_elementwise_f64 | nchypergeom_wallenius.logcdf |
| scifort_nchypergeom_wallenius_probability_bridge | nchypergeom_wallenius_logpmf | scifort_nchypergeom_wallenius_logpmf_f64 | scifort_nchypergeom_wallenius_logpmf_vec_f64 |  | scifort_nchypergeom_wallenius_logpmf_elementwise_f64 | nchypergeom_wallenius.logpmf |
| scifort_nchypergeom_wallenius_probability_bridge | nchypergeom_wallenius_logsf | scifort_nchypergeom_wallenius_logsf_f64 | scifort_nchypergeom_wallenius_logsf_vec_f64 |  | scifort_nchypergeom_wallenius_logsf_elementwise_f64 | nchypergeom_wallenius.logsf |
| scifort_nchypergeom_wallenius_probability_bridge | nchypergeom_wallenius_pmf | scifort_nchypergeom_wallenius_pmf_f64 | scifort_nchypergeom_wallenius_pmf_vec_f64 |  | scifort_nchypergeom_wallenius_pmf_elementwise_f64 | nchypergeom_wallenius.pmf |
| scifort_nchypergeom_wallenius_probability_bridge | nchypergeom_wallenius_ppf | scifort_nchypergeom_wallenius_ppf_f64 | scifort_nchypergeom_wallenius_ppf_vec_f64 |  | scifort_nchypergeom_wallenius_ppf_elementwise_f64 | nchypergeom_wallenius.ppf |
| scifort_nchypergeom_wallenius_probability_bridge | nchypergeom_wallenius_sf | scifort_nchypergeom_wallenius_sf_f64 | scifort_nchypergeom_wallenius_sf_vec_f64 |  | scifort_nchypergeom_wallenius_sf_elementwise_f64 | nchypergeom_wallenius.sf |
| scifort_nct_probability_bridge | nct_cdf | scifort_nct_cdf_f64 | scifort_nct_cdf_vec_f64 |  | scifort_nct_cdf_elementwise_f64 | nct.cdf |
| scifort_nct_probability_bridge | nct_isf | scifort_nct_isf_f64 | scifort_nct_isf_vec_f64 |  | scifort_nct_isf_elementwise_f64 | nct.isf |
| scifort_nct_probability_bridge | nct_logcdf | scifort_nct_logcdf_f64 | scifort_nct_logcdf_vec_f64 |  | scifort_nct_logcdf_elementwise_f64 | nct.logcdf |
| scifort_nct_probability_bridge | nct_logpdf | scifort_nct_logpdf_f64 | scifort_nct_logpdf_vec_f64 |  | scifort_nct_logpdf_elementwise_f64 | nct.logpdf |
| scifort_nct_probability_bridge | nct_logsf | scifort_nct_logsf_f64 | scifort_nct_logsf_vec_f64 |  | scifort_nct_logsf_elementwise_f64 | nct.logsf |
| scifort_nct_probability_bridge | nct_pdf | scifort_nct_pdf_f64 | scifort_nct_pdf_vec_f64 |  | scifort_nct_pdf_elementwise_f64 | nct.pdf |
| scifort_nct_probability_bridge | nct_ppf | scifort_nct_ppf_f64 | scifort_nct_ppf_vec_f64 |  | scifort_nct_ppf_elementwise_f64 | nct.ppf |
| scifort_nct_probability_bridge | nct_sf | scifort_nct_sf_f64 | scifort_nct_sf_vec_f64 |  | scifort_nct_sf_elementwise_f64 | nct.sf |
| scifort_ncx2_probability_bridge | ncx2_cdf | scifort_ncx2_cdf_f64 | scifort_ncx2_cdf_vec_f64 |  | scifort_ncx2_cdf_elementwise_f64 | ncx2.cdf |
| scifort_ncx2_probability_bridge | ncx2_isf | scifort_ncx2_isf_f64 | scifort_ncx2_isf_vec_f64 |  | scifort_ncx2_isf_elementwise_f64 | ncx2.isf |
| scifort_ncx2_probability_bridge | ncx2_logcdf | scifort_ncx2_logcdf_f64 | scifort_ncx2_logcdf_vec_f64 |  | scifort_ncx2_logcdf_elementwise_f64 | ncx2.logcdf |
| scifort_ncx2_probability_bridge | ncx2_logpdf | scifort_ncx2_logpdf_f64 | scifort_ncx2_logpdf_vec_f64 |  | scifort_ncx2_logpdf_elementwise_f64 | ncx2.logpdf |
| scifort_ncx2_probability_bridge | ncx2_logsf | scifort_ncx2_logsf_f64 | scifort_ncx2_logsf_vec_f64 |  | scifort_ncx2_logsf_elementwise_f64 | ncx2.logsf |
| scifort_ncx2_probability_bridge | ncx2_pdf | scifort_ncx2_pdf_f64 | scifort_ncx2_pdf_vec_f64 |  | scifort_ncx2_pdf_elementwise_f64 | ncx2.pdf |
| scifort_ncx2_probability_bridge | ncx2_ppf | scifort_ncx2_ppf_f64 | scifort_ncx2_ppf_vec_f64 |  | scifort_ncx2_ppf_elementwise_f64 | ncx2.ppf |
| scifort_ncx2_probability_bridge | ncx2_sf | scifort_ncx2_sf_f64 | scifort_ncx2_sf_vec_f64 |  | scifort_ncx2_sf_elementwise_f64 | ncx2.sf |
| scifort_ndimage_chamfer_bridge | distance_transform_cdt |  |  | scifort_ndimage_chamfer_distance_transform_cdt |  | ndimage_chamfer.distance_transform_cdt |
| scifort_ndimage_chamfer_bridge | distance_transform_weighted_cdt |  |  | scifort_ndimage_chamfer_distance_transform_weighted_cdt |  | ndimage_chamfer.distance_transform_weighted_cdt |
| scifort_ndimage_distance_bridge | distance_transform_bf |  |  | scifort_ndimage_distance_distance_transform_bf |  | ndimage_distance.distance_transform_bf |
| scifort_ndimage_distance_bridge | distance_transform_edt |  |  | scifort_ndimage_distance_distance_transform_edt |  | ndimage_distance.distance_transform_edt |
| scifort_ndimage_filters_bridge | convolve1d_complex |  |  | scifort_ndimage_filters_convolve1d_complex |  | ndimage_filters.convolve1d_complex |
| scifort_ndimage_filters_bridge | convolve1d_real |  |  | scifort_ndimage_filters_convolve1d_real |  | ndimage_filters.convolve1d_real |
| scifort_ndimage_filters_bridge | convolve_complex |  |  | scifort_ndimage_filters_convolve_complex |  | ndimage_filters.convolve_complex |
| scifort_ndimage_filters_bridge | convolve_real |  |  | scifort_ndimage_filters_convolve_real |  | ndimage_filters.convolve_real |
| scifort_ndimage_filters_bridge | correlate1d_complex |  |  | scifort_ndimage_filters_correlate1d_complex |  | ndimage_filters.correlate1d_complex |
| scifort_ndimage_filters_bridge | correlate1d_real |  |  | scifort_ndimage_filters_correlate1d_real |  | ndimage_filters.correlate1d_real |
| scifort_ndimage_filters_bridge | correlate_complex |  |  | scifort_ndimage_filters_correlate_complex |  | ndimage_filters.correlate_complex |
| scifort_ndimage_filters_bridge | correlate_real |  |  | scifort_ndimage_filters_correlate_real |  | ndimage_filters.correlate_real |
| scifort_ndimage_filters_bridge | laplace |  |  | scifort_ndimage_filters_laplace |  | ndimage_filters.laplace |
| scifort_ndimage_filters_bridge | maximum_filter1d |  |  | scifort_ndimage_filters_maximum_filter1d |  | ndimage_filters.maximum_filter1d |
| scifort_ndimage_filters_bridge | minimum_filter1d |  |  | scifort_ndimage_filters_minimum_filter1d |  | ndimage_filters.minimum_filter1d |
| scifort_ndimage_filters_bridge | prewitt |  |  | scifort_ndimage_filters_prewitt |  | ndimage_filters.prewitt |
| scifort_ndimage_filters_bridge | sobel |  |  | scifort_ndimage_filters_sobel |  | ndimage_filters.sobel |
| scifort_ndimage_filters_bridge | uniform1d_complex |  |  | scifort_ndimage_filters_uniform1d_complex |  | ndimage_filters.uniform1d_complex |
| scifort_ndimage_filters_bridge | uniform1d_real |  |  | scifort_ndimage_filters_uniform1d_real |  | ndimage_filters.uniform1d_real |
| scifort_ndimage_filters_bridge | uniform_complex_scalar |  |  | scifort_ndimage_filters_uniform_complex_scalar |  | ndimage_filters.uniform_complex_scalar |
| scifort_ndimage_filters_bridge | uniform_complex_vector |  |  | scifort_ndimage_filters_uniform_complex_vector |  | ndimage_filters.uniform_complex_vector |
| scifort_ndimage_filters_bridge | uniform_real_scalar |  |  | scifort_ndimage_filters_uniform_real_scalar |  | ndimage_filters.uniform_real_scalar |
| scifort_ndimage_filters_bridge | uniform_real_vector |  |  | scifort_ndimage_filters_uniform_real_vector |  | ndimage_filters.uniform_real_vector |
| scifort_ndimage_fourier_bridge | fourier_ellipsoid_scalar |  |  | scifort_ndimage_fourier_fourier_ellipsoid_scalar |  | ndimage_fourier.fourier_ellipsoid_scalar |
| scifort_ndimage_fourier_bridge | fourier_ellipsoid_vector |  |  | scifort_ndimage_fourier_fourier_ellipsoid_vector |  | ndimage_fourier.fourier_ellipsoid_vector |
| scifort_ndimage_fourier_bridge | fourier_gaussian_scalar |  |  | scifort_ndimage_fourier_fourier_gaussian_scalar |  | ndimage_fourier.fourier_gaussian_scalar |
| scifort_ndimage_fourier_bridge | fourier_gaussian_vector |  |  | scifort_ndimage_fourier_fourier_gaussian_vector |  | ndimage_fourier.fourier_gaussian_vector |
| scifort_ndimage_fourier_bridge | fourier_shift_scalar |  |  | scifort_ndimage_fourier_fourier_shift_scalar |  | ndimage_fourier.fourier_shift_scalar |
| scifort_ndimage_fourier_bridge | fourier_shift_vector |  |  | scifort_ndimage_fourier_fourier_shift_vector |  | ndimage_fourier.fourier_shift_vector |
| scifort_ndimage_fourier_bridge | fourier_uniform_scalar |  |  | scifort_ndimage_fourier_fourier_uniform_scalar |  | ndimage_fourier.fourier_uniform_scalar |
| scifort_ndimage_fourier_bridge | fourier_uniform_vector |  |  | scifort_ndimage_fourier_fourier_uniform_vector |  | ndimage_fourier.fourier_uniform_vector |
| scifort_ndimage_gaussian_bridge | gaussian1d_complex |  |  | scifort_ndimage_gaussian_gaussian1d_complex |  | ndimage_gaussian.gaussian1d_complex |
| scifort_ndimage_gaussian_bridge | gaussian1d_real |  |  | scifort_ndimage_gaussian_gaussian1d_real |  | ndimage_gaussian.gaussian1d_real |
| scifort_ndimage_gaussian_bridge | gaussian_complex_scalar |  |  | scifort_ndimage_gaussian_gaussian_complex_scalar |  | ndimage_gaussian.gaussian_complex_scalar |
| scifort_ndimage_gaussian_bridge | gaussian_complex_vector |  |  | scifort_ndimage_gaussian_gaussian_complex_vector |  | ndimage_gaussian.gaussian_complex_vector |
| scifort_ndimage_gaussian_bridge | gaussian_laplace_scalar |  |  | scifort_ndimage_gaussian_gaussian_laplace_scalar |  | ndimage_gaussian.gaussian_laplace_scalar |
| scifort_ndimage_gaussian_bridge | gaussian_laplace_vector |  |  | scifort_ndimage_gaussian_gaussian_laplace_vector |  | ndimage_gaussian.gaussian_laplace_vector |
| scifort_ndimage_gaussian_bridge | gaussian_real_scalar |  |  | scifort_ndimage_gaussian_gaussian_real_scalar |  | ndimage_gaussian.gaussian_real_scalar |
| scifort_ndimage_gaussian_bridge | gaussian_real_vector |  |  | scifort_ndimage_gaussian_gaussian_real_vector |  | ndimage_gaussian.gaussian_real_vector |
| scifort_ndimage_gaussian_bridge | gradient_magnitude_scalar |  |  | scifort_ndimage_gaussian_gradient_magnitude_scalar |  | ndimage_gaussian.gradient_magnitude_scalar |
| scifort_ndimage_gaussian_bridge | gradient_magnitude_vector |  |  | scifort_ndimage_gaussian_gradient_magnitude_vector |  | ndimage_gaussian.gradient_magnitude_vector |
| scifort_ndimage_generic_bridge | generic_filter1d_complex |  |  | scifort_ndimage_generic_generic_filter1d_complex |  | ndimage_generic.generic_filter1d_complex |
| scifort_ndimage_generic_bridge | generic_filter1d_real |  |  | scifort_ndimage_generic_generic_filter1d_real |  | ndimage_generic.generic_filter1d_real |
| scifort_ndimage_generic_bridge | generic_filter_complex |  |  | scifort_ndimage_generic_generic_filter_complex |  | ndimage_generic.generic_filter_complex |
| scifort_ndimage_generic_bridge | generic_filter_real |  |  | scifort_ndimage_generic_generic_filter_real |  | ndimage_generic.generic_filter_real |
| scifort_ndimage_generic_bridge | generic_gradient_magnitude_complex |  |  | scifort_ndimage_generic_generic_gradient_magnitude_complex |  | ndimage_generic.generic_gradient_magnitude_complex |
| scifort_ndimage_generic_bridge | generic_gradient_magnitude_real |  |  | scifort_ndimage_generic_generic_gradient_magnitude_real |  | ndimage_generic.generic_gradient_magnitude_real |
| scifort_ndimage_generic_bridge | generic_laplace_complex |  |  | scifort_ndimage_generic_generic_laplace_complex |  | ndimage_generic.generic_laplace_complex |
| scifort_ndimage_generic_bridge | generic_laplace_real |  |  | scifort_ndimage_generic_generic_laplace_real |  | ndimage_generic.generic_laplace_real |
| scifort_ndimage_grey_bridge | black_tophat |  |  | scifort_ndimage_grey_black_tophat |  | ndimage_grey.black_tophat |
| scifort_ndimage_grey_bridge | grey_closing |  |  | scifort_ndimage_grey_grey_closing |  | ndimage_grey.grey_closing |
| scifort_ndimage_grey_bridge | grey_dilation |  |  | scifort_ndimage_grey_grey_dilation |  | ndimage_grey.grey_dilation |
| scifort_ndimage_grey_bridge | grey_erosion |  |  | scifort_ndimage_grey_grey_erosion |  | ndimage_grey.grey_erosion |
| scifort_ndimage_grey_bridge | grey_opening |  |  | scifort_ndimage_grey_grey_opening |  | ndimage_grey.grey_opening |
| scifort_ndimage_grey_bridge | morphological_gradient |  |  | scifort_ndimage_grey_morphological_gradient |  | ndimage_grey.morphological_gradient |
| scifort_ndimage_grey_bridge | morphological_laplace |  |  | scifort_ndimage_grey_morphological_laplace |  | ndimage_grey.morphological_laplace |
| scifort_ndimage_grey_bridge | white_tophat |  |  | scifort_ndimage_grey_white_tophat |  | ndimage_grey.white_tophat |
| scifort_ndimage_measurements_bridge | bounding_boxes |  |  | scifort_ndimage_measurements_bounding_boxes |  | ndimage_measurements.bounding_boxes |
| scifort_ndimage_measurements_bridge | center_of_mass |  |  | scifort_ndimage_measurements_center_of_mass |  | ndimage_measurements.center_of_mass |
| scifort_ndimage_measurements_bridge | count_labels |  |  | scifort_ndimage_measurements_count_labels |  | ndimage_measurements.count_labels |
| scifort_ndimage_measurements_bridge | extrema_labels |  |  | scifort_ndimage_measurements_extrema_labels |  | ndimage_measurements.extrema_labels |
| scifort_ndimage_measurements_bridge | find_objects |  |  | scifort_ndimage_measurements_find_objects |  | ndimage_measurements.find_objects |
| scifort_ndimage_measurements_bridge | histogram_labels |  |  | scifort_ndimage_measurements_histogram_labels |  | ndimage_measurements.histogram_labels |
| scifort_ndimage_measurements_bridge | labeled_comprehension |  |  | scifort_ndimage_measurements_labeled_comprehension |  | ndimage_measurements.labeled_comprehension |
| scifort_ndimage_measurements_bridge | maximum_labels |  |  | scifort_ndimage_measurements_maximum_labels |  | ndimage_measurements.maximum_labels |
| scifort_ndimage_measurements_bridge | maximum_position |  |  | scifort_ndimage_measurements_maximum_position |  | ndimage_measurements.maximum_position |
| scifort_ndimage_measurements_bridge | mean_labels |  |  | scifort_ndimage_measurements_mean_labels |  | ndimage_measurements.mean_labels |
| scifort_ndimage_measurements_bridge | minimum_labels |  |  | scifort_ndimage_measurements_minimum_labels |  | ndimage_measurements.minimum_labels |
| scifort_ndimage_measurements_bridge | minimum_position |  |  | scifort_ndimage_measurements_minimum_position |  | ndimage_measurements.minimum_position |
| scifort_ndimage_measurements_bridge | standard_deviation_labels |  |  | scifort_ndimage_measurements_standard_deviation_labels |  | ndimage_measurements.standard_deviation_labels |
| scifort_ndimage_measurements_bridge | sum_labels |  |  | scifort_ndimage_measurements_sum_labels |  | ndimage_measurements.sum_labels |
| scifort_ndimage_measurements_bridge | value_indices |  |  | scifort_ndimage_measurements_value_indices |  | ndimage_measurements.value_indices |
| scifort_ndimage_measurements_bridge | variance_labels |  |  | scifort_ndimage_measurements_variance_labels |  | ndimage_measurements.variance_labels |
| scifort_ndimage_morphology_bridge | binary_closing |  |  | scifort_ndimage_morphology_binary_closing |  | ndimage_morphology.binary_closing |
| scifort_ndimage_morphology_bridge | binary_dilation |  |  | scifort_ndimage_morphology_binary_dilation |  | ndimage_morphology.binary_dilation |
| scifort_ndimage_morphology_bridge | binary_erosion |  |  | scifort_ndimage_morphology_binary_erosion |  | ndimage_morphology.binary_erosion |
| scifort_ndimage_morphology_bridge | binary_fill_holes |  |  | scifort_ndimage_morphology_binary_fill_holes |  | ndimage_morphology.binary_fill_holes |
| scifort_ndimage_morphology_bridge | binary_hit_or_miss |  |  | scifort_ndimage_morphology_binary_hit_or_miss |  | ndimage_morphology.binary_hit_or_miss |
| scifort_ndimage_morphology_bridge | binary_opening |  |  | scifort_ndimage_morphology_binary_opening |  | ndimage_morphology.binary_opening |
| scifort_ndimage_morphology_bridge | binary_propagation |  |  | scifort_ndimage_morphology_binary_propagation |  | ndimage_morphology.binary_propagation |
| scifort_ndimage_morphology_bridge | generate_binary_structure |  |  | scifort_ndimage_morphology_generate_binary_structure |  | ndimage_morphology.generate_binary_structure |
| scifort_ndimage_morphology_bridge | iterate_structure |  |  | scifort_ndimage_morphology_iterate_structure |  | ndimage_morphology.iterate_structure |
| scifort_ndimage_morphology_bridge | label_integer |  |  | scifort_ndimage_morphology_label_integer |  | ndimage_morphology.label_integer |
| scifort_ndimage_morphology_bridge | label_logical |  |  | scifort_ndimage_morphology_label_logical |  | ndimage_morphology.label_logical |
| scifort_ndimage_morphology_bridge | label_real |  |  | scifort_ndimage_morphology_label_real |  | ndimage_morphology.label_real |
| scifort_ndimage_order_bridge | maximum_scalar |  |  | scifort_ndimage_order_maximum_scalar |  | ndimage_order.maximum_scalar |
| scifort_ndimage_order_bridge | maximum_vector |  |  | scifort_ndimage_order_maximum_vector |  | ndimage_order.maximum_vector |
| scifort_ndimage_order_bridge | median_filter_scalar |  |  | scifort_ndimage_order_median_filter_scalar |  | ndimage_order.median_filter_scalar |
| scifort_ndimage_order_bridge | median_filter_vector |  |  | scifort_ndimage_order_median_filter_vector |  | ndimage_order.median_filter_vector |
| scifort_ndimage_order_bridge | minimum_scalar |  |  | scifort_ndimage_order_minimum_scalar |  | ndimage_order.minimum_scalar |
| scifort_ndimage_order_bridge | minimum_vector |  |  | scifort_ndimage_order_minimum_vector |  | ndimage_order.minimum_vector |
| scifort_ndimage_order_bridge | percentile_filter_scalar |  |  | scifort_ndimage_order_percentile_filter_scalar |  | ndimage_order.percentile_filter_scalar |
| scifort_ndimage_order_bridge | percentile_filter_vector |  |  | scifort_ndimage_order_percentile_filter_vector |  | ndimage_order.percentile_filter_vector |
| scifort_ndimage_order_bridge | rank_filter_scalar |  |  | scifort_ndimage_order_rank_filter_scalar |  | ndimage_order.rank_filter_scalar |
| scifort_ndimage_order_bridge | rank_filter_vector |  |  | scifort_ndimage_order_rank_filter_vector |  | ndimage_order.rank_filter_vector |
| scifort_ndimage_vectorized_bridge | vectorized_filter_c2r |  |  | scifort_ndimage_vectorized_vectorized_filter_c2r |  | ndimage_vectorized.vectorized_filter_c2r |
| scifort_ndimage_vectorized_bridge | vectorized_filter_complex |  |  | scifort_ndimage_vectorized_vectorized_filter_complex |  | ndimage_vectorized.vectorized_filter_complex |
| scifort_ndimage_vectorized_bridge | vectorized_filter_multi_c2r_flat |  |  | scifort_ndimage_vectorized_vectorized_filter_multi_c2r_flat |  | ndimage_vectorized.vectorized_filter_multi_c2r_flat |
| scifort_ndimage_vectorized_bridge | vectorized_filter_multi_c2r_grid |  |  | scifort_ndimage_vectorized_vectorized_filter_multi_c2r_grid |  | ndimage_vectorized.vectorized_filter_multi_c2r_grid |
| scifort_ndimage_vectorized_bridge | vectorized_filter_multi_complex_flat |  |  | scifort_ndimage_vectorized_vectorized_filter_multi_complex_flat |  | ndimage_vectorized.vectorized_filter_multi_complex_flat |
| scifort_ndimage_vectorized_bridge | vectorized_filter_multi_complex_grid |  |  | scifort_ndimage_vectorized_vectorized_filter_multi_complex_grid |  | ndimage_vectorized.vectorized_filter_multi_complex_grid |
| scifort_ndimage_vectorized_bridge | vectorized_filter_multi_r2c_flat |  |  | scifort_ndimage_vectorized_vectorized_filter_multi_r2c_flat |  | ndimage_vectorized.vectorized_filter_multi_r2c_flat |
| scifort_ndimage_vectorized_bridge | vectorized_filter_multi_r2c_grid |  |  | scifort_ndimage_vectorized_vectorized_filter_multi_r2c_grid |  | ndimage_vectorized.vectorized_filter_multi_r2c_grid |
| scifort_ndimage_vectorized_bridge | vectorized_filter_multi_real_flat |  |  | scifort_ndimage_vectorized_vectorized_filter_multi_real_flat |  | ndimage_vectorized.vectorized_filter_multi_real_flat |
| scifort_ndimage_vectorized_bridge | vectorized_filter_multi_real_grid |  |  | scifort_ndimage_vectorized_vectorized_filter_multi_real_grid |  | ndimage_vectorized.vectorized_filter_multi_real_grid |
| scifort_ndimage_vectorized_bridge | vectorized_filter_r2c |  |  | scifort_ndimage_vectorized_vectorized_filter_r2c |  | ndimage_vectorized.vectorized_filter_r2c |
| scifort_ndimage_vectorized_bridge | vectorized_filter_real |  |  | scifort_ndimage_vectorized_vectorized_filter_real |  | ndimage_vectorized.vectorized_filter_real |
| scifort_ndimage_watershed_bridge | watershed_ift |  |  | scifort_ndimage_watershed_watershed_ift |  | ndimage_watershed.watershed_ift |
| scifort_negative_binomial_probability_bridge | negative_binomial_cdf | scifort_negative_binomial_cdf_f64 | scifort_negative_binomial_cdf_vec_f64 |  | scifort_negative_binomial_cdf_elementwise_f64 | negative_binomial.cdf |
| scifort_negative_binomial_probability_bridge | negative_binomial_isf | scifort_negative_binomial_isf_f64 | scifort_negative_binomial_isf_vec_f64 |  | scifort_negative_binomial_isf_elementwise_f64 | negative_binomial.isf |
| scifort_negative_binomial_probability_bridge | negative_binomial_logcdf | scifort_negative_binomial_logcdf_f64 | scifort_negative_binomial_logcdf_vec_f64 |  | scifort_negative_binomial_logcdf_elementwise_f64 | negative_binomial.logcdf |
| scifort_negative_binomial_probability_bridge | negative_binomial_logpmf | scifort_negative_binomial_logpmf_f64 | scifort_negative_binomial_logpmf_vec_f64 |  | scifort_negative_binomial_logpmf_elementwise_f64 | negative_binomial.logpmf |
| scifort_negative_binomial_probability_bridge | negative_binomial_logsf | scifort_negative_binomial_logsf_f64 | scifort_negative_binomial_logsf_vec_f64 |  | scifort_negative_binomial_logsf_elementwise_f64 | negative_binomial.logsf |
| scifort_negative_binomial_probability_bridge | negative_binomial_pmf | scifort_negative_binomial_pmf_f64 | scifort_negative_binomial_pmf_vec_f64 |  | scifort_negative_binomial_pmf_elementwise_f64 | negative_binomial.pmf |
| scifort_negative_binomial_probability_bridge | negative_binomial_ppf | scifort_negative_binomial_ppf_f64 | scifort_negative_binomial_ppf_vec_f64 |  | scifort_negative_binomial_ppf_elementwise_f64 | negative_binomial.ppf |
| scifort_negative_binomial_probability_bridge | negative_binomial_sf | scifort_negative_binomial_sf_f64 | scifort_negative_binomial_sf_vec_f64 |  | scifort_negative_binomial_sf_elementwise_f64 | negative_binomial.sf |
| scifort_nested_integration_bridge | nested_dblquad |  |  | scifort_dblquad_f64 |  | nested_integration.dblquad |
| scifort_nested_integration_bridge | nested_lebedev_rule |  |  | scifort_lebedev_rule_f64 |  | nested_integration.lebedev_rule |
| scifort_nested_integration_bridge | nested_lebedev_size |  |  | scifort_lebedev_size |  | nested_integration.lebedev_size |
| scifort_nested_integration_bridge | nested_nquad |  |  | scifort_nquad_f64 |  | nested_integration.nquad |
| scifort_nested_integration_bridge | nested_tplquad |  |  | scifort_tplquad_f64 |  | nested_integration.tplquad |
| scifort_nhypergeom_probability_bridge | nhypergeom_cdf | scifort_nhypergeom_cdf_f64 | scifort_nhypergeom_cdf_vec_f64 |  | scifort_nhypergeom_cdf_elementwise_f64 | nhypergeom.cdf |
| scifort_nhypergeom_probability_bridge | nhypergeom_isf | scifort_nhypergeom_isf_f64 | scifort_nhypergeom_isf_vec_f64 |  | scifort_nhypergeom_isf_elementwise_f64 | nhypergeom.isf |
| scifort_nhypergeom_probability_bridge | nhypergeom_logcdf | scifort_nhypergeom_logcdf_f64 | scifort_nhypergeom_logcdf_vec_f64 |  | scifort_nhypergeom_logcdf_elementwise_f64 | nhypergeom.logcdf |
| scifort_nhypergeom_probability_bridge | nhypergeom_logpmf | scifort_nhypergeom_logpmf_f64 | scifort_nhypergeom_logpmf_vec_f64 |  | scifort_nhypergeom_logpmf_elementwise_f64 | nhypergeom.logpmf |
| scifort_nhypergeom_probability_bridge | nhypergeom_logsf | scifort_nhypergeom_logsf_f64 | scifort_nhypergeom_logsf_vec_f64 |  | scifort_nhypergeom_logsf_elementwise_f64 | nhypergeom.logsf |
| scifort_nhypergeom_probability_bridge | nhypergeom_pmf | scifort_nhypergeom_pmf_f64 | scifort_nhypergeom_pmf_vec_f64 |  | scifort_nhypergeom_pmf_elementwise_f64 | nhypergeom.pmf |
| scifort_nhypergeom_probability_bridge | nhypergeom_ppf | scifort_nhypergeom_ppf_f64 | scifort_nhypergeom_ppf_vec_f64 |  | scifort_nhypergeom_ppf_elementwise_f64 | nhypergeom.ppf |
| scifort_nhypergeom_probability_bridge | nhypergeom_sf | scifort_nhypergeom_sf_f64 | scifort_nhypergeom_sf_vec_f64 |  | scifort_nhypergeom_sf_elementwise_f64 | nhypergeom.sf |
| scifort_normal | normal_cdf | scifort_normal_cdf_f64 | scifort_normal_cdf_vec_f64 |  | scifort_normal_cdf_elementwise_f64 | normal.cdf |
| scifort_normal | normal_isf | scifort_normal_isf_f64 | scifort_normal_isf_vec_f64 |  | scifort_normal_isf_elementwise_f64 | normal.isf |
| scifort_normal | normal_logcdf | scifort_normal_logcdf_f64 | scifort_normal_logcdf_vec_f64 |  | scifort_normal_logcdf_elementwise_f64 | normal.logcdf |
| scifort_normal | normal_logpdf | scifort_normal_logpdf_f64 | scifort_normal_logpdf_vec_f64 |  | scifort_normal_logpdf_elementwise_f64 | normal.logpdf |
| scifort_normal | normal_logsf | scifort_normal_logsf_f64 | scifort_normal_logsf_vec_f64 |  | scifort_normal_logsf_elementwise_f64 | normal.logsf |
| scifort_normal | normal_pdf | scifort_normal_pdf_f64 | scifort_normal_pdf_vec_f64 |  | scifort_normal_pdf_elementwise_f64 | normal.pdf |
| scifort_normal | normal_ppf | scifort_normal_ppf_f64 | scifort_normal_ppf_vec_f64 |  | scifort_normal_ppf_elementwise_f64 | normal.ppf |
| scifort_normal | normal_sf | scifort_normal_sf_f64 | scifort_normal_sf_vec_f64 |  | scifort_normal_sf_elementwise_f64 | normal.sf |
| scifort_normal_inverse_gamma | normal_inverse_gamma_logpdf |  |  | scifort_normal_inverse_gamma_logpdf_f64 |  | normal_inverse_gamma.logpdf |
| scifort_normal_inverse_gamma | normal_inverse_gamma_mean |  |  | scifort_normal_inverse_gamma_mean_f64 |  | normal_inverse_gamma.mean |
| scifort_normal_inverse_gamma | normal_inverse_gamma_pdf |  |  | scifort_normal_inverse_gamma_pdf_f64 |  | normal_inverse_gamma.pdf |
| scifort_normal_inverse_gamma | normal_inverse_gamma_rvs |  |  | scifort_normal_inverse_gamma_rvs_f64 |  | normal_inverse_gamma.rvs |
| scifort_normal_inverse_gamma | normal_inverse_gamma_rvs_array |  |  | scifort_normal_inverse_gamma_rvs_array_f64 |  | normal_inverse_gamma.rvs_array |
| scifort_normal_inverse_gamma | normal_inverse_gamma_var |  |  | scifort_normal_inverse_gamma_var_f64 |  | normal_inverse_gamma.var |
| scifort_norminvgauss_probability_bridge | norminvgauss_cdf | scifort_norminvgauss_cdf_f64 | scifort_norminvgauss_cdf_vec_f64 |  | scifort_norminvgauss_cdf_elementwise_f64 | norminvgauss.cdf |
| scifort_norminvgauss_probability_bridge | norminvgauss_isf | scifort_norminvgauss_isf_f64 | scifort_norminvgauss_isf_vec_f64 |  | scifort_norminvgauss_isf_elementwise_f64 | norminvgauss.isf |
| scifort_norminvgauss_probability_bridge | norminvgauss_logcdf | scifort_norminvgauss_logcdf_f64 | scifort_norminvgauss_logcdf_vec_f64 |  | scifort_norminvgauss_logcdf_elementwise_f64 | norminvgauss.logcdf |
| scifort_norminvgauss_probability_bridge | norminvgauss_logpdf | scifort_norminvgauss_logpdf_f64 | scifort_norminvgauss_logpdf_vec_f64 |  | scifort_norminvgauss_logpdf_elementwise_f64 | norminvgauss.logpdf |
| scifort_norminvgauss_probability_bridge | norminvgauss_logsf | scifort_norminvgauss_logsf_f64 | scifort_norminvgauss_logsf_vec_f64 |  | scifort_norminvgauss_logsf_elementwise_f64 | norminvgauss.logsf |
| scifort_norminvgauss_probability_bridge | norminvgauss_pdf | scifort_norminvgauss_pdf_f64 | scifort_norminvgauss_pdf_vec_f64 |  | scifort_norminvgauss_pdf_elementwise_f64 | norminvgauss.pdf |
| scifort_norminvgauss_probability_bridge | norminvgauss_ppf | scifort_norminvgauss_ppf_f64 | scifort_norminvgauss_ppf_vec_f64 |  | scifort_norminvgauss_ppf_elementwise_f64 | norminvgauss.ppf |
| scifort_norminvgauss_probability_bridge | norminvgauss_sf | scifort_norminvgauss_sf_f64 | scifort_norminvgauss_sf_vec_f64 |  | scifort_norminvgauss_sf_elementwise_f64 | norminvgauss.sf |
| scifort_ode_bridge | ode_arrays |  |  | scifort_ode_arrays_f64 |  | ode.arrays |
| scifort_ode_bridge | ode_csc_arrays |  |  | scifort_ode_csc_arrays_f64 |  | ode.csc_arrays |
| scifort_ode_bridge | ode_csc_info |  |  | scifort_ode_csc_info_f64 |  | ode.csc_info |
| scifort_ode_bridge | ode_csc_make |  |  | scifort_ode_csc_make_f64 |  | ode.csc_make |
| scifort_ode_bridge | ode_csc_release |  |  | scifort_ode_csc_release_f64 |  | ode.csc_release |
| scifort_ode_bridge | ode_dense |  |  | scifort_ode_dense_f64 |  | ode.dense |
| scifort_ode_bridge | ode_destroy |  |  | scifort_ode_destroy_f64 |  | ode.destroy |
| scifort_ode_bridge | ode_diagnostics |  |  | scifort_ode_diagnostics_f64 |  | ode.diagnostics |
| scifort_ode_bridge | ode_event |  |  | scifort_ode_event_f64 |  | ode.event |
| scifort_ode_bridge | ode_info |  |  | scifort_ode_info_f64 |  | ode.info |
| scifort_ode_bridge | ode_message |  |  | scifort_ode_message_f64 |  | ode.message |
| scifort_ode_bridge | ode_odeint |  |  | scifort_ode_odeint_f64 |  | ode.odeint |
| scifort_ode_bridge | ode_solve |  |  | scifort_ode_solve_f64 |  | ode.solve |
| scifort_ode_bridge | ode_solve_sparse |  |  | scifort_ode_solve_sparse_f64 |  | ode.solve_sparse |
| scifort_operator_bridge | id_adaptive |  |  | scifort_operator_id_complex_id_adaptive |  | operator_id_complex.id_adaptive |
| scifort_operator_bridge | id_fixed |  |  | scifort_operator_id_complex_id_fixed |  | operator_id_complex.id_fixed |
| scifort_operator_bridge | svd_adaptive |  |  | scifort_operator_svd_complex_svd_adaptive |  | operator_svd_complex.svd_adaptive |
| scifort_operator_bridge | svd_fixed |  |  | scifort_operator_svd_complex_svd_fixed |  | operator_svd_complex.svd_fixed |
| scifort_ortho_group | ortho_group_rvs |  |  | scifort_ortho_group_rvs_f64 |  | ortho_group.rvs |
| scifort_ortho_group | ortho_group_rvs_array |  |  | scifort_ortho_group_rvs_array_f64 |  | ortho_group.rvs_array |
| scifort_ortho_group | ortho_group_status_invalid_shape |  |  |  |  |  |
| scifort_ortho_group | ortho_group_status_numerical_failure |  |  |  |  |  |
| scifort_ortho_group | ortho_group_status_success |  |  |  |  |  |
| scifort_parabolic_cylinder_values_bridge | values_pbdn_seq |  |  | scifort_pbdn_seq_f64 |  | parabolic_cylinder_values.pbdn_seq |
| scifort_parabolic_cylinder_values_bridge | values_pbdv |  |  | scifort_pbdv_f64 |  | parabolic_cylinder_values.pbdv |
| scifort_parabolic_cylinder_values_bridge | values_pbdv_array |  |  | scifort_pbdv_array_f64 |  | parabolic_cylinder_values.pbdv_array |
| scifort_parabolic_cylinder_values_bridge | values_pbdv_seq |  |  | scifort_pbdv_seq_f64 |  | parabolic_cylinder_values.pbdv_seq |
| scifort_parabolic_cylinder_values_bridge | values_pbvv |  |  | scifort_pbvv_f64 |  | parabolic_cylinder_values.pbvv |
| scifort_parabolic_cylinder_values_bridge | values_pbvv_array |  |  | scifort_pbvv_array_f64 |  | parabolic_cylinder_values.pbvv_array |
| scifort_parabolic_cylinder_values_bridge | values_pbvv_seq |  |  | scifort_pbvv_seq_f64 |  | parabolic_cylinder_values.pbvv_seq |
| scifort_parabolic_cylinder_values_bridge | values_pbwa |  |  | scifort_pbwa_f64 |  | parabolic_cylinder_values.pbwa |
| scifort_parabolic_cylinder_values_bridge | values_pbwa_array |  |  | scifort_pbwa_array_f64 |  | parabolic_cylinder_values.pbwa_array |
| scifort_pareto_probability_bridge | pareto_cdf | scifort_pareto_cdf_f64 | scifort_pareto_cdf_vec_f64 |  | scifort_pareto_cdf_elementwise_f64 | pareto.cdf |
| scifort_pareto_probability_bridge | pareto_isf | scifort_pareto_isf_f64 | scifort_pareto_isf_vec_f64 |  | scifort_pareto_isf_elementwise_f64 | pareto.isf |
| scifort_pareto_probability_bridge | pareto_logcdf | scifort_pareto_logcdf_f64 | scifort_pareto_logcdf_vec_f64 |  | scifort_pareto_logcdf_elementwise_f64 | pareto.logcdf |
| scifort_pareto_probability_bridge | pareto_logpdf | scifort_pareto_logpdf_f64 | scifort_pareto_logpdf_vec_f64 |  | scifort_pareto_logpdf_elementwise_f64 | pareto.logpdf |
| scifort_pareto_probability_bridge | pareto_logsf | scifort_pareto_logsf_f64 | scifort_pareto_logsf_vec_f64 |  | scifort_pareto_logsf_elementwise_f64 | pareto.logsf |
| scifort_pareto_probability_bridge | pareto_pdf | scifort_pareto_pdf_f64 | scifort_pareto_pdf_vec_f64 |  | scifort_pareto_pdf_elementwise_f64 | pareto.pdf |
| scifort_pareto_probability_bridge | pareto_ppf | scifort_pareto_ppf_f64 | scifort_pareto_ppf_vec_f64 |  | scifort_pareto_ppf_elementwise_f64 | pareto.ppf |
| scifort_pareto_probability_bridge | pareto_sf | scifort_pareto_sf_f64 | scifort_pareto_sf_vec_f64 |  | scifort_pareto_sf_elementwise_f64 | pareto.sf |
| scifort_pearson3_probability_bridge | pearson3_cdf | scifort_pearson3_cdf_f64 | scifort_pearson3_cdf_vec_f64 |  | scifort_pearson3_cdf_elementwise_f64 | pearson3.cdf |
| scifort_pearson3_probability_bridge | pearson3_isf | scifort_pearson3_isf_f64 | scifort_pearson3_isf_vec_f64 |  | scifort_pearson3_isf_elementwise_f64 | pearson3.isf |
| scifort_pearson3_probability_bridge | pearson3_logcdf | scifort_pearson3_logcdf_f64 | scifort_pearson3_logcdf_vec_f64 |  | scifort_pearson3_logcdf_elementwise_f64 | pearson3.logcdf |
| scifort_pearson3_probability_bridge | pearson3_logpdf | scifort_pearson3_logpdf_f64 | scifort_pearson3_logpdf_vec_f64 |  | scifort_pearson3_logpdf_elementwise_f64 | pearson3.logpdf |
| scifort_pearson3_probability_bridge | pearson3_logsf | scifort_pearson3_logsf_f64 | scifort_pearson3_logsf_vec_f64 |  | scifort_pearson3_logsf_elementwise_f64 | pearson3.logsf |
| scifort_pearson3_probability_bridge | pearson3_pdf | scifort_pearson3_pdf_f64 | scifort_pearson3_pdf_vec_f64 |  | scifort_pearson3_pdf_elementwise_f64 | pearson3.pdf |
| scifort_pearson3_probability_bridge | pearson3_ppf | scifort_pearson3_ppf_f64 | scifort_pearson3_ppf_vec_f64 |  | scifort_pearson3_ppf_elementwise_f64 | pearson3.ppf |
| scifort_pearson3_probability_bridge | pearson3_sf | scifort_pearson3_sf_f64 | scifort_pearson3_sf_vec_f64 |  | scifort_pearson3_sf_elementwise_f64 | pearson3.sf |
| scifort_planck_probability_bridge | planck_cdf | scifort_planck_cdf_f64 | scifort_planck_cdf_vec_f64 |  | scifort_planck_cdf_elementwise_f64 | planck.cdf |
| scifort_planck_probability_bridge | planck_isf | scifort_planck_isf_f64 | scifort_planck_isf_vec_f64 |  | scifort_planck_isf_elementwise_f64 | planck.isf |
| scifort_planck_probability_bridge | planck_logcdf | scifort_planck_logcdf_f64 | scifort_planck_logcdf_vec_f64 |  | scifort_planck_logcdf_elementwise_f64 | planck.logcdf |
| scifort_planck_probability_bridge | planck_logpmf | scifort_planck_logpmf_f64 | scifort_planck_logpmf_vec_f64 |  | scifort_planck_logpmf_elementwise_f64 | planck.logpmf |
| scifort_planck_probability_bridge | planck_logsf | scifort_planck_logsf_f64 | scifort_planck_logsf_vec_f64 |  | scifort_planck_logsf_elementwise_f64 | planck.logsf |
| scifort_planck_probability_bridge | planck_pmf | scifort_planck_pmf_f64 | scifort_planck_pmf_vec_f64 |  | scifort_planck_pmf_elementwise_f64 | planck.pmf |
| scifort_planck_probability_bridge | planck_ppf | scifort_planck_ppf_f64 | scifort_planck_ppf_vec_f64 |  | scifort_planck_ppf_elementwise_f64 | planck.ppf |
| scifort_planck_probability_bridge | planck_sf | scifort_planck_sf_f64 | scifort_planck_sf_vec_f64 |  | scifort_planck_sf_elementwise_f64 | planck.sf |
| scifort_poisson_binom | poisson_binom_cdf |  |  | scifort_poisson_binom_cdf_explicit_f64 |  | poisson_binom.cdf |
| scifort_poisson_binom | poisson_binom_isf |  |  | scifort_poisson_binom_isf_explicit_f64 |  | poisson_binom.isf |
| scifort_poisson_binom | poisson_binom_logcdf |  |  | scifort_poisson_binom_logcdf_explicit_f64 |  | poisson_binom.logcdf |
| scifort_poisson_binom | poisson_binom_logpmf |  |  | scifort_poisson_binom_logpmf_explicit_f64 |  | poisson_binom.logpmf |
| scifort_poisson_binom | poisson_binom_logpmf_derivative_p |  |  | scifort_poisson_binom_logpmf_derivative_p_explicit_f64 |  | poisson_binom.logpmf_derivative_p |
| scifort_poisson_binom | poisson_binom_logsf |  |  | scifort_poisson_binom_logsf_explicit_f64 |  | poisson_binom.logsf |
| scifort_poisson_binom | poisson_binom_pmf |  |  | scifort_poisson_binom_pmf_explicit_f64 |  | poisson_binom.pmf |
| scifort_poisson_binom | poisson_binom_ppf |  |  | scifort_poisson_binom_ppf_explicit_f64 |  | poisson_binom.ppf |
| scifort_poisson_binom | poisson_binom_sf |  |  | scifort_poisson_binom_sf_explicit_f64 |  | poisson_binom.sf |
| scifort_poisson_probability_bridge | poisson_cdf | scifort_poisson_cdf_f64 | scifort_poisson_cdf_vec_f64 |  | scifort_poisson_cdf_elementwise_f64 | poisson.cdf |
| scifort_poisson_probability_bridge | poisson_isf | scifort_poisson_isf_f64 | scifort_poisson_isf_vec_f64 |  | scifort_poisson_isf_elementwise_f64 | poisson.isf |
| scifort_poisson_probability_bridge | poisson_logcdf | scifort_poisson_logcdf_f64 | scifort_poisson_logcdf_vec_f64 |  | scifort_poisson_logcdf_elementwise_f64 | poisson.logcdf |
| scifort_poisson_probability_bridge | poisson_logpmf | scifort_poisson_logpmf_f64 | scifort_poisson_logpmf_vec_f64 |  | scifort_poisson_logpmf_elementwise_f64 | poisson.logpmf |
| scifort_poisson_probability_bridge | poisson_logsf | scifort_poisson_logsf_f64 | scifort_poisson_logsf_vec_f64 |  | scifort_poisson_logsf_elementwise_f64 | poisson.logsf |
| scifort_poisson_probability_bridge | poisson_pmf | scifort_poisson_pmf_f64 | scifort_poisson_pmf_vec_f64 |  | scifort_poisson_pmf_elementwise_f64 | poisson.pmf |
| scifort_poisson_probability_bridge | poisson_ppf | scifort_poisson_ppf_f64 | scifort_poisson_ppf_vec_f64 |  | scifort_poisson_ppf_elementwise_f64 | poisson.ppf |
| scifort_poisson_probability_bridge | poisson_sf | scifort_poisson_sf_f64 | scifort_poisson_sf_vec_f64 |  | scifort_poisson_sf_elementwise_f64 | poisson.sf |
| scifort_polynomial_coefficients_bridge | values_chebyc |  |  | scifort_coefficients_chebyc_f64 |  | polynomial_coefficients.chebyc |
| scifort_polynomial_coefficients_bridge | values_chebys |  |  | scifort_coefficients_chebys_f64 |  | polynomial_coefficients.chebys |
| scifort_polynomial_coefficients_bridge | values_chebyt |  |  | scifort_coefficients_chebyt_f64 |  | polynomial_coefficients.chebyt |
| scifort_polynomial_coefficients_bridge | values_chebyu |  |  | scifort_coefficients_chebyu_f64 |  | polynomial_coefficients.chebyu |
| scifort_polynomial_coefficients_bridge | values_gegenbauer |  |  | scifort_coefficients_gegenbauer_f64 |  | polynomial_coefficients.gegenbauer |
| scifort_polynomial_coefficients_bridge | values_genlaguerre |  |  | scifort_coefficients_genlaguerre_f64 |  | polynomial_coefficients.genlaguerre |
| scifort_polynomial_coefficients_bridge | values_hermite |  |  | scifort_coefficients_hermite_f64 |  | polynomial_coefficients.hermite |
| scifort_polynomial_coefficients_bridge | values_hermitenorm |  |  | scifort_coefficients_hermitenorm_f64 |  | polynomial_coefficients.hermitenorm |
| scifort_polynomial_coefficients_bridge | values_jacobi |  |  | scifort_coefficients_jacobi_f64 |  | polynomial_coefficients.jacobi |
| scifort_polynomial_coefficients_bridge | values_laguerre |  |  | scifort_coefficients_laguerre_f64 |  | polynomial_coefficients.laguerre |
| scifort_polynomial_coefficients_bridge | values_legendre |  |  | scifort_coefficients_legendre_f64 |  | polynomial_coefficients.legendre |
| scifort_polynomial_coefficients_bridge | values_sh_chebyt |  |  | scifort_coefficients_sh_chebyt_f64 |  | polynomial_coefficients.sh_chebyt |
| scifort_polynomial_coefficients_bridge | values_sh_chebyu |  |  | scifort_coefficients_sh_chebyu_f64 |  | polynomial_coefficients.sh_chebyu |
| scifort_polynomial_coefficients_bridge | values_sh_jacobi |  |  | scifort_coefficients_sh_jacobi_f64 |  | polynomial_coefficients.sh_jacobi |
| scifort_polynomial_coefficients_bridge | values_sh_legendre |  |  | scifort_coefficients_sh_legendre_f64 |  | polynomial_coefficients.sh_legendre |
| scifort_polynomial_quadrature_bridge | values_roots_chebyc |  |  | scifort_roots_chebyc_f64 |  | polynomial_quadrature.roots_chebyc |
| scifort_polynomial_quadrature_bridge | values_roots_chebys |  |  | scifort_roots_chebys_f64 |  | polynomial_quadrature.roots_chebys |
| scifort_polynomial_quadrature_bridge | values_roots_chebyt |  |  | scifort_roots_chebyt_f64 |  | polynomial_quadrature.roots_chebyt |
| scifort_polynomial_quadrature_bridge | values_roots_chebyu |  |  | scifort_roots_chebyu_f64 |  | polynomial_quadrature.roots_chebyu |
| scifort_polynomial_quadrature_bridge | values_roots_gegenbauer |  |  | scifort_roots_gegenbauer_f64 |  | polynomial_quadrature.roots_gegenbauer |
| scifort_polynomial_quadrature_bridge | values_roots_genlaguerre |  |  | scifort_roots_genlaguerre_f64 |  | polynomial_quadrature.roots_genlaguerre |
| scifort_polynomial_quadrature_bridge | values_roots_hermite |  |  | scifort_roots_hermite_f64 |  | polynomial_quadrature.roots_hermite |
| scifort_polynomial_quadrature_bridge | values_roots_hermitenorm |  |  | scifort_roots_hermitenorm_f64 |  | polynomial_quadrature.roots_hermitenorm |
| scifort_polynomial_quadrature_bridge | values_roots_jacobi |  |  | scifort_roots_jacobi_f64 |  | polynomial_quadrature.roots_jacobi |
| scifort_polynomial_quadrature_bridge | values_roots_laguerre |  |  | scifort_roots_laguerre_f64 |  | polynomial_quadrature.roots_laguerre |
| scifort_polynomial_quadrature_bridge | values_roots_legendre |  |  | scifort_roots_legendre_f64 |  | polynomial_quadrature.roots_legendre |
| scifort_polynomial_quadrature_bridge | values_roots_sh_chebyt |  |  | scifort_roots_sh_chebyt_f64 |  | polynomial_quadrature.roots_sh_chebyt |
| scifort_polynomial_quadrature_bridge | values_roots_sh_chebyu |  |  | scifort_roots_sh_chebyu_f64 |  | polynomial_quadrature.roots_sh_chebyu |
| scifort_polynomial_quadrature_bridge | values_roots_sh_jacobi |  |  | scifort_roots_sh_jacobi_f64 |  | polynomial_quadrature.roots_sh_jacobi |
| scifort_polynomial_quadrature_bridge | values_roots_sh_legendre |  |  | scifort_roots_sh_legendre_f64 |  | polynomial_quadrature.roots_sh_legendre |
| scifort_polynomial_values_bridge | values_assoc_laguerre |  |  | scifort_assoc_laguerre_f64 |  | polynomial_values.assoc_laguerre |
| scifort_polynomial_values_bridge | values_assoc_laguerre_array |  |  | scifort_assoc_laguerre_array_f64 |  | polynomial_values.assoc_laguerre_array |
| scifort_polynomial_values_bridge | values_eval_chebyc |  |  | scifort_eval_chebyc_f64 |  | polynomial_values.eval_chebyc |
| scifort_polynomial_values_bridge | values_eval_chebyc_array |  |  | scifort_eval_chebyc_array_f64 |  | polynomial_values.eval_chebyc_array |
| scifort_polynomial_values_bridge | values_eval_chebys |  |  | scifort_eval_chebys_f64 |  | polynomial_values.eval_chebys |
| scifort_polynomial_values_bridge | values_eval_chebys_array |  |  | scifort_eval_chebys_array_f64 |  | polynomial_values.eval_chebys_array |
| scifort_polynomial_values_bridge | values_eval_chebyt |  |  | scifort_eval_chebyt_f64 |  | polynomial_values.eval_chebyt |
| scifort_polynomial_values_bridge | values_eval_chebyt_array |  |  | scifort_eval_chebyt_array_f64 |  | polynomial_values.eval_chebyt_array |
| scifort_polynomial_values_bridge | values_eval_chebyu |  |  | scifort_eval_chebyu_f64 |  | polynomial_values.eval_chebyu |
| scifort_polynomial_values_bridge | values_eval_chebyu_array |  |  | scifort_eval_chebyu_array_f64 |  | polynomial_values.eval_chebyu_array |
| scifort_polynomial_values_bridge | values_eval_gegenbauer |  |  | scifort_eval_gegenbauer_f64 |  | polynomial_values.eval_gegenbauer |
| scifort_polynomial_values_bridge | values_eval_gegenbauer_array |  |  | scifort_eval_gegenbauer_array_f64 |  | polynomial_values.eval_gegenbauer_array |
| scifort_polynomial_values_bridge | values_eval_genlaguerre |  |  | scifort_eval_genlaguerre_f64 |  | polynomial_values.eval_genlaguerre |
| scifort_polynomial_values_bridge | values_eval_genlaguerre_array |  |  | scifort_eval_genlaguerre_array_f64 |  | polynomial_values.eval_genlaguerre_array |
| scifort_polynomial_values_bridge | values_eval_hermite |  |  | scifort_eval_hermite_f64 |  | polynomial_values.eval_hermite |
| scifort_polynomial_values_bridge | values_eval_hermite_array |  |  | scifort_eval_hermite_array_f64 |  | polynomial_values.eval_hermite_array |
| scifort_polynomial_values_bridge | values_eval_hermitenorm |  |  | scifort_eval_hermitenorm_f64 |  | polynomial_values.eval_hermitenorm |
| scifort_polynomial_values_bridge | values_eval_hermitenorm_array |  |  | scifort_eval_hermitenorm_array_f64 |  | polynomial_values.eval_hermitenorm_array |
| scifort_polynomial_values_bridge | values_eval_jacobi |  |  | scifort_eval_jacobi_f64 |  | polynomial_values.eval_jacobi |
| scifort_polynomial_values_bridge | values_eval_jacobi_array |  |  | scifort_eval_jacobi_array_f64 |  | polynomial_values.eval_jacobi_array |
| scifort_polynomial_values_bridge | values_eval_laguerre |  |  | scifort_eval_laguerre_f64 |  | polynomial_values.eval_laguerre |
| scifort_polynomial_values_bridge | values_eval_laguerre_array |  |  | scifort_eval_laguerre_array_f64 |  | polynomial_values.eval_laguerre_array |
| scifort_polynomial_values_bridge | values_eval_legendre |  |  | scifort_eval_legendre_f64 |  | polynomial_values.eval_legendre |
| scifort_polynomial_values_bridge | values_eval_legendre_array |  |  | scifort_eval_legendre_array_f64 |  | polynomial_values.eval_legendre_array |
| scifort_polynomial_values_bridge | values_eval_sh_chebyt |  |  | scifort_eval_sh_chebyt_f64 |  | polynomial_values.eval_sh_chebyt |
| scifort_polynomial_values_bridge | values_eval_sh_chebyt_array |  |  | scifort_eval_sh_chebyt_array_f64 |  | polynomial_values.eval_sh_chebyt_array |
| scifort_polynomial_values_bridge | values_eval_sh_chebyu |  |  | scifort_eval_sh_chebyu_f64 |  | polynomial_values.eval_sh_chebyu |
| scifort_polynomial_values_bridge | values_eval_sh_chebyu_array |  |  | scifort_eval_sh_chebyu_array_f64 |  | polynomial_values.eval_sh_chebyu_array |
| scifort_polynomial_values_bridge | values_eval_sh_jacobi |  |  | scifort_eval_sh_jacobi_f64 |  | polynomial_values.eval_sh_jacobi |
| scifort_polynomial_values_bridge | values_eval_sh_jacobi_array |  |  | scifort_eval_sh_jacobi_array_f64 |  | polynomial_values.eval_sh_jacobi_array |
| scifort_polynomial_values_bridge | values_eval_sh_legendre |  |  | scifort_eval_sh_legendre_f64 |  | polynomial_values.eval_sh_legendre |
| scifort_polynomial_values_bridge | values_eval_sh_legendre_array |  |  | scifort_eval_sh_legendre_array_f64 |  | polynomial_values.eval_sh_legendre_array |
| scifort_power_transform_bridge | power_boxcox_fit |  |  | scifort_boxcox_fit_f64 |  | power_transform.boxcox_fit |
| scifort_power_transform_bridge | power_boxcox_llf |  |  | scifort_boxcox_llf_f64 |  | power_transform.boxcox_llf |
| scifort_power_transform_bridge | power_boxcox_llf_columns |  |  | scifort_boxcox_llf_columns_f64 |  | power_transform.boxcox_llf_columns |
| scifort_power_transform_bridge | power_boxcox_llf_grid |  |  | scifort_boxcox_llf_grid_f64 |  | power_transform.boxcox_llf_grid |
| scifort_power_transform_bridge | power_boxcox_normmax |  |  | scifort_boxcox_normmax_f64 |  | power_transform.boxcox_normmax |
| scifort_power_transform_bridge | power_boxcox_normmax_all |  |  | scifort_boxcox_normmax_all_f64 |  | power_transform.boxcox_normmax_all |
| scifort_power_transform_bridge | power_yeojohnson_fit |  |  | scifort_yeojohnson_fit_f64 |  | power_transform.yeojohnson_fit |
| scifort_power_transform_bridge | power_yeojohnson_llf |  |  | scifort_yeojohnson_llf_f64 |  | power_transform.yeojohnson_llf |
| scifort_power_transform_bridge | power_yeojohnson_llf_columns |  |  | scifort_yeojohnson_llf_columns_f64 |  | power_transform.yeojohnson_llf_columns |
| scifort_power_transform_bridge | power_yeojohnson_llf_grid |  |  | scifort_yeojohnson_llf_grid_f64 |  | power_transform.yeojohnson_llf_grid |
| scifort_power_transform_bridge | power_yeojohnson_normmax |  |  | scifort_yeojohnson_normmax_f64 |  | power_transform.yeojohnson_normmax |
| scifort_power_transform_nd_bridge | power_boxcox_llf_reduce |  |  | scifort_boxcox_llf_reduce_f64 |  | power_transform.boxcox_llf_reduce |
| scifort_power_transform_nd_bridge | power_yeojohnson_llf_reduce |  |  | scifort_yeojohnson_llf_reduce_f64 |  | power_transform.yeojohnson_llf_reduce |
| scifort_powerlaw_probability_bridge | powerlaw_cdf | scifort_powerlaw_cdf_f64 | scifort_powerlaw_cdf_vec_f64 |  | scifort_powerlaw_cdf_elementwise_f64 | powerlaw.cdf |
| scifort_powerlaw_probability_bridge | powerlaw_isf | scifort_powerlaw_isf_f64 | scifort_powerlaw_isf_vec_f64 |  | scifort_powerlaw_isf_elementwise_f64 | powerlaw.isf |
| scifort_powerlaw_probability_bridge | powerlaw_logcdf | scifort_powerlaw_logcdf_f64 | scifort_powerlaw_logcdf_vec_f64 |  | scifort_powerlaw_logcdf_elementwise_f64 | powerlaw.logcdf |
| scifort_powerlaw_probability_bridge | powerlaw_logpdf | scifort_powerlaw_logpdf_f64 | scifort_powerlaw_logpdf_vec_f64 |  | scifort_powerlaw_logpdf_elementwise_f64 | powerlaw.logpdf |
| scifort_powerlaw_probability_bridge | powerlaw_logsf | scifort_powerlaw_logsf_f64 | scifort_powerlaw_logsf_vec_f64 |  | scifort_powerlaw_logsf_elementwise_f64 | powerlaw.logsf |
| scifort_powerlaw_probability_bridge | powerlaw_pdf | scifort_powerlaw_pdf_f64 | scifort_powerlaw_pdf_vec_f64 |  | scifort_powerlaw_pdf_elementwise_f64 | powerlaw.pdf |
| scifort_powerlaw_probability_bridge | powerlaw_ppf | scifort_powerlaw_ppf_f64 | scifort_powerlaw_ppf_vec_f64 |  | scifort_powerlaw_ppf_elementwise_f64 | powerlaw.ppf |
| scifort_powerlaw_probability_bridge | powerlaw_sf | scifort_powerlaw_sf_f64 | scifort_powerlaw_sf_vec_f64 |  | scifort_powerlaw_sf_elementwise_f64 | powerlaw.sf |
| scifort_powerlognorm_probability_bridge | powerlognorm_cdf | scifort_powerlognorm_cdf_f64 | scifort_powerlognorm_cdf_vec_f64 |  | scifort_powerlognorm_cdf_elementwise_f64 | powerlognorm.cdf |
| scifort_powerlognorm_probability_bridge | powerlognorm_isf | scifort_powerlognorm_isf_f64 | scifort_powerlognorm_isf_vec_f64 |  | scifort_powerlognorm_isf_elementwise_f64 | powerlognorm.isf |
| scifort_powerlognorm_probability_bridge | powerlognorm_logcdf | scifort_powerlognorm_logcdf_f64 | scifort_powerlognorm_logcdf_vec_f64 |  | scifort_powerlognorm_logcdf_elementwise_f64 | powerlognorm.logcdf |
| scifort_powerlognorm_probability_bridge | powerlognorm_logpdf | scifort_powerlognorm_logpdf_f64 | scifort_powerlognorm_logpdf_vec_f64 |  | scifort_powerlognorm_logpdf_elementwise_f64 | powerlognorm.logpdf |
| scifort_powerlognorm_probability_bridge | powerlognorm_logsf | scifort_powerlognorm_logsf_f64 | scifort_powerlognorm_logsf_vec_f64 |  | scifort_powerlognorm_logsf_elementwise_f64 | powerlognorm.logsf |
| scifort_powerlognorm_probability_bridge | powerlognorm_pdf | scifort_powerlognorm_pdf_f64 | scifort_powerlognorm_pdf_vec_f64 |  | scifort_powerlognorm_pdf_elementwise_f64 | powerlognorm.pdf |
| scifort_powerlognorm_probability_bridge | powerlognorm_ppf | scifort_powerlognorm_ppf_f64 | scifort_powerlognorm_ppf_vec_f64 |  | scifort_powerlognorm_ppf_elementwise_f64 | powerlognorm.ppf |
| scifort_powerlognorm_probability_bridge | powerlognorm_sf | scifort_powerlognorm_sf_f64 | scifort_powerlognorm_sf_vec_f64 |  | scifort_powerlognorm_sf_elementwise_f64 | powerlognorm.sf |
| scifort_powernorm_probability_bridge | powernorm_cdf | scifort_powernorm_cdf_f64 | scifort_powernorm_cdf_vec_f64 |  | scifort_powernorm_cdf_elementwise_f64 | powernorm.cdf |
| scifort_powernorm_probability_bridge | powernorm_isf | scifort_powernorm_isf_f64 | scifort_powernorm_isf_vec_f64 |  | scifort_powernorm_isf_elementwise_f64 | powernorm.isf |
| scifort_powernorm_probability_bridge | powernorm_logcdf | scifort_powernorm_logcdf_f64 | scifort_powernorm_logcdf_vec_f64 |  | scifort_powernorm_logcdf_elementwise_f64 | powernorm.logcdf |
| scifort_powernorm_probability_bridge | powernorm_logpdf | scifort_powernorm_logpdf_f64 | scifort_powernorm_logpdf_vec_f64 |  | scifort_powernorm_logpdf_elementwise_f64 | powernorm.logpdf |
| scifort_powernorm_probability_bridge | powernorm_logsf | scifort_powernorm_logsf_f64 | scifort_powernorm_logsf_vec_f64 |  | scifort_powernorm_logsf_elementwise_f64 | powernorm.logsf |
| scifort_powernorm_probability_bridge | powernorm_pdf | scifort_powernorm_pdf_f64 | scifort_powernorm_pdf_vec_f64 |  | scifort_powernorm_pdf_elementwise_f64 | powernorm.pdf |
| scifort_powernorm_probability_bridge | powernorm_ppf | scifort_powernorm_ppf_f64 | scifort_powernorm_ppf_vec_f64 |  | scifort_powernorm_ppf_elementwise_f64 | powernorm.ppf |
| scifort_powernorm_probability_bridge | powernorm_sf | scifort_powernorm_sf_f64 | scifort_powernorm_sf_vec_f64 |  | scifort_powernorm_sf_elementwise_f64 | powernorm.sf |
| scifort_probability_plot_bridge | plot_boxcox_normplot |  |  | scifort_boxcox_normplot_f64 |  | plots.boxcox_normplot |
| scifort_probability_plot_bridge | plot_ppcc_max |  |  | scifort_ppcc_max_f64 |  | plots.ppcc_max |
| scifort_probability_plot_bridge | plot_ppcc_plot |  |  | scifort_ppcc_plot_f64 |  | plots.ppcc_plot |
| scifort_probability_plot_bridge | plot_probplot |  |  | scifort_probplot_f64 |  | plots.probplot |
| scifort_probability_plot_bridge | plot_yeojohnson_normplot |  |  | scifort_yeojohnson_normplot_f64 |  | plots.yeojohnson_normplot |
| scifort_probability_plot_callbacks_bridge | callbacks_ppcc_max |  |  | scifort_ppcc_max_callback_f64 |  | plot_callbacks.ppcc_max |
| scifort_probability_plot_callbacks_bridge | callbacks_ppcc_plot |  |  | scifort_ppcc_plot_callback_f64 |  | plot_callbacks.ppcc_plot |
| scifort_probability_plot_callbacks_bridge | callbacks_probplot |  |  | scifort_probplot_callback_f64 |  | plot_callbacks.probplot |
| scifort_qmc_bridge | qmc_discrepancy |  |  | scifort_qmc_discrepancy_f64 |  | qmc.discrepancy |
| scifort_qmc_bridge | qmc_geometric_discrepancy |  |  | scifort_qmc_geometric_discrepancy_f64 |  | qmc.geometric_discrepancy |
| scifort_qmc_bridge | qmc_lloyd |  |  | scifort_qmc_lloyd_f64 |  | qmc.lloyd |
| scifort_qmc_bridge | qmc_random_cd |  |  | scifort_qmc_random_cd_f64 |  | qmc.random_cd |
| scifort_qmc_bridge | qmc_scale |  |  | scifort_qmc_scale_f64 |  | qmc.scale |
| scifort_qmc_bridge | qmc_update_discrepancy |  |  | scifort_qmc_update_discrepancy_f64 |  | qmc.update_discrepancy |
| scifort_qmc_bridge | qmc_van_der_corput |  |  | scifort_qmc_van_der_corput_f64 |  | qmc.van_der_corput |
| scifort_qmc_engine_bridge | engine_count |  |  | scifort_qmc_engine_count_i64 |  | qmc_engine.count |
| scifort_qmc_engine_bridge | engine_create |  |  | scifort_qmc_engine_create_f64 |  | qmc_engine.create |
| scifort_qmc_engine_bridge | engine_destroy |  |  | scifort_qmc_engine_destroy_f64 |  | qmc_engine.destroy |
| scifort_qmc_engine_bridge | engine_fast_forward |  |  | scifort_qmc_engine_fast_forward_f64 |  | qmc_engine.fast_forward |
| scifort_qmc_engine_bridge | engine_random |  |  | scifort_qmc_engine_random_f64 |  | qmc_engine.random |
| scifort_qmc_engine_bridge | engine_reset |  |  | scifort_qmc_engine_reset_f64 |  | qmc_engine.reset |
| scifort_qmc_sampler_bridge | sampler_counts |  |  | scifort_qmc_sampler_counts_f64 |  | qmc_sampler.counts |
| scifort_qmc_sampler_bridge | sampler_destroy |  |  | scifort_qmc_sampler_destroy_f64 |  | qmc_sampler.destroy |
| scifort_qmc_sampler_bridge | sampler_disk_create |  |  | scifort_qmc_sampler_disk_create_f64 |  | qmc_sampler.disk_create |
| scifort_qmc_sampler_bridge | sampler_integers |  |  | scifort_qmc_sampler_integers_i32 |  | qmc_sampler.integers |
| scifort_qmc_sampler_bridge | sampler_integers64 |  |  | scifort_qmc_sampler_integers_i64 |  | qmc_sampler.integers64 |
| scifort_qmc_sampler_bridge | sampler_multinomial_create |  |  | scifort_qmc_sampler_multinomial_create_f64 |  | qmc_sampler.multinomial_create |
| scifort_qmc_sampler_bridge | sampler_normal_create |  |  | scifort_qmc_sampler_normal_create_f64 |  | qmc_sampler.normal_create |
| scifort_qmc_sampler_bridge | sampler_points |  |  | scifort_qmc_sampler_points_f64 |  | qmc_sampler.points |
| scifort_qmc_sampler_bridge | sampler_reset |  |  | scifort_qmc_sampler_reset_f64 |  | qmc_sampler.reset |
| scifort_quadrature_bridge | quadrature_cumulative_simpson |  |  | scifort_cumulative_simpson_f64 |  | quadrature.cumulative_simpson |
| scifort_quadrature_bridge | quadrature_cumulative_trapezoid |  |  | scifort_cumulative_trapezoid_f64 |  | quadrature.cumulative_trapezoid |
| scifort_quadrature_bridge | quadrature_fixed_quad |  |  | scifort_fixed_quad_f64 |  | quadrature.fixed_quad |
| scifort_quadrature_bridge | quadrature_newton_cotes_nodes |  |  | scifort_newton_cotes_nodes_f64 |  | quadrature.newton_cotes_nodes |
| scifort_quadrature_bridge | quadrature_newton_cotes_order |  |  | scifort_newton_cotes_order_f64 |  | quadrature.newton_cotes_order |
| scifort_quadrature_bridge | quadrature_romb |  |  | scifort_romb_f64 |  | quadrature.romb |
| scifort_quadrature_bridge | quadrature_simpson |  |  | scifort_simpson_f64 |  | quadrature.simpson |
| scifort_quadrature_bridge | quadrature_trapezoid |  |  | scifort_trapezoid_f64 |  | quadrature.trapezoid |
| scifort_randint_probability_bridge | randint_cdf | scifort_randint_cdf_f64 | scifort_randint_cdf_vec_f64 |  | scifort_randint_cdf_elementwise_f64 | randint.cdf |
| scifort_randint_probability_bridge | randint_isf | scifort_randint_isf_f64 | scifort_randint_isf_vec_f64 |  | scifort_randint_isf_elementwise_f64 | randint.isf |
| scifort_randint_probability_bridge | randint_logcdf | scifort_randint_logcdf_f64 | scifort_randint_logcdf_vec_f64 |  | scifort_randint_logcdf_elementwise_f64 | randint.logcdf |
| scifort_randint_probability_bridge | randint_logpmf | scifort_randint_logpmf_f64 | scifort_randint_logpmf_vec_f64 |  | scifort_randint_logpmf_elementwise_f64 | randint.logpmf |
| scifort_randint_probability_bridge | randint_logsf | scifort_randint_logsf_f64 | scifort_randint_logsf_vec_f64 |  | scifort_randint_logsf_elementwise_f64 | randint.logsf |
| scifort_randint_probability_bridge | randint_pmf | scifort_randint_pmf_f64 | scifort_randint_pmf_vec_f64 |  | scifort_randint_pmf_elementwise_f64 | randint.pmf |
| scifort_randint_probability_bridge | randint_ppf | scifort_randint_ppf_f64 | scifort_randint_ppf_vec_f64 |  | scifort_randint_ppf_elementwise_f64 | randint.ppf |
| scifort_randint_probability_bridge | randint_sf | scifort_randint_sf_f64 | scifort_randint_sf_vec_f64 |  | scifort_randint_sf_elementwise_f64 | randint.sf |
| scifort_random_correlation | random_correlation_rvs |  |  | scifort_random_correlation_rvs_f64 |  | random_correlation.rvs |
| scifort_random_correlation | random_correlation_status_invalid_parameter |  |  |  |  |  |
| scifort_random_correlation | random_correlation_status_invalid_shape |  |  |  |  |  |
| scifort_random_correlation | random_correlation_status_numerical_failure |  |  |  |  |  |
| scifort_random_correlation | random_correlation_status_success |  |  |  |  |  |
| scifort_random_table | random_table_logpmf |  |  | scifort_random_table_logpmf_f64 |  | random_table.logpmf |
| scifort_random_table | random_table_mean |  |  | scifort_random_table_mean_f64 |  | random_table.mean |
| scifort_random_table | random_table_pmf |  |  | scifort_random_table_pmf_f64 |  | random_table.pmf |
| scifort_random_table | random_table_rvs |  |  | scifort_random_table_rvs_f64 |  | random_table.rvs |
| scifort_random_table | random_table_rvs_array |  |  | scifort_random_table_rvs_array_f64 |  | random_table.rvs_array |
| scifort_random_table | random_table_status_invalid_parameter |  |  |  |  |  |
| scifort_random_table | random_table_status_invalid_shape |  |  |  |  |  |
| scifort_random_table | random_table_status_numerical_failure |  |  |  |  |  |
| scifort_random_table | random_table_status_success |  |  |  |  |  |
| scifort_rank_circular_kstat_bridge | slices_circmean |  |  | scifort_descriptive_circmean_slices_f64 |  | descriptive_slices.circmean |
| scifort_rank_circular_kstat_bridge | slices_circstd |  |  | scifort_descriptive_circstd_slices_f64 |  | descriptive_slices.circstd |
| scifort_rank_circular_kstat_bridge | slices_circvar |  |  | scifort_descriptive_circvar_slices_f64 |  | descriptive_slices.circvar |
| scifort_rank_circular_kstat_bridge | slices_kstat |  |  | scifort_descriptive_kstat_slices_f64 |  | descriptive_slices.kstat |
| scifort_rank_circular_kstat_bridge | slices_kstatvar |  |  | scifort_descriptive_kstatvar_slices_f64 |  | descriptive_slices.kstatvar |
| scifort_rank_circular_kstat_bridge | slices_rankdata |  |  | scifort_descriptive_rankdata_slices_f64 |  | descriptive_slices.rankdata |
| scifort_rank_circular_kstat_bridge | slices_tiecorrect |  |  | scifort_descriptive_tiecorrect_slices_f64 |  | descriptive_slices.tiecorrect |
| scifort_rayleigh_probability_bridge | rayleigh_cdf | scifort_rayleigh_cdf_f64 | scifort_rayleigh_cdf_vec_f64 |  | scifort_rayleigh_cdf_elementwise_f64 | rayleigh.cdf |
| scifort_rayleigh_probability_bridge | rayleigh_isf | scifort_rayleigh_isf_f64 | scifort_rayleigh_isf_vec_f64 |  | scifort_rayleigh_isf_elementwise_f64 | rayleigh.isf |
| scifort_rayleigh_probability_bridge | rayleigh_logcdf | scifort_rayleigh_logcdf_f64 | scifort_rayleigh_logcdf_vec_f64 |  | scifort_rayleigh_logcdf_elementwise_f64 | rayleigh.logcdf |
| scifort_rayleigh_probability_bridge | rayleigh_logpdf | scifort_rayleigh_logpdf_f64 | scifort_rayleigh_logpdf_vec_f64 |  | scifort_rayleigh_logpdf_elementwise_f64 | rayleigh.logpdf |
| scifort_rayleigh_probability_bridge | rayleigh_logsf | scifort_rayleigh_logsf_f64 | scifort_rayleigh_logsf_vec_f64 |  | scifort_rayleigh_logsf_elementwise_f64 | rayleigh.logsf |
| scifort_rayleigh_probability_bridge | rayleigh_pdf | scifort_rayleigh_pdf_f64 | scifort_rayleigh_pdf_vec_f64 |  | scifort_rayleigh_pdf_elementwise_f64 | rayleigh.pdf |
| scifort_rayleigh_probability_bridge | rayleigh_ppf | scifort_rayleigh_ppf_f64 | scifort_rayleigh_ppf_vec_f64 |  | scifort_rayleigh_ppf_elementwise_f64 | rayleigh.ppf |
| scifort_rayleigh_probability_bridge | rayleigh_sf | scifort_rayleigh_sf_f64 | scifort_rayleigh_sf_vec_f64 |  | scifort_rayleigh_sf_elementwise_f64 | rayleigh.sf |
| scifort_rdist_probability_bridge | rdist_cdf | scifort_rdist_cdf_f64 | scifort_rdist_cdf_vec_f64 |  | scifort_rdist_cdf_elementwise_f64 | rdist.cdf |
| scifort_rdist_probability_bridge | rdist_isf | scifort_rdist_isf_f64 | scifort_rdist_isf_vec_f64 |  | scifort_rdist_isf_elementwise_f64 | rdist.isf |
| scifort_rdist_probability_bridge | rdist_logcdf | scifort_rdist_logcdf_f64 | scifort_rdist_logcdf_vec_f64 |  | scifort_rdist_logcdf_elementwise_f64 | rdist.logcdf |
| scifort_rdist_probability_bridge | rdist_logpdf | scifort_rdist_logpdf_f64 | scifort_rdist_logpdf_vec_f64 |  | scifort_rdist_logpdf_elementwise_f64 | rdist.logpdf |
| scifort_rdist_probability_bridge | rdist_logsf | scifort_rdist_logsf_f64 | scifort_rdist_logsf_vec_f64 |  | scifort_rdist_logsf_elementwise_f64 | rdist.logsf |
| scifort_rdist_probability_bridge | rdist_pdf | scifort_rdist_pdf_f64 | scifort_rdist_pdf_vec_f64 |  | scifort_rdist_pdf_elementwise_f64 | rdist.pdf |
| scifort_rdist_probability_bridge | rdist_ppf | scifort_rdist_ppf_f64 | scifort_rdist_ppf_vec_f64 |  | scifort_rdist_ppf_elementwise_f64 | rdist.ppf |
| scifort_rdist_probability_bridge | rdist_sf | scifort_rdist_sf_f64 | scifort_rdist_sf_vec_f64 |  | scifort_rdist_sf_elementwise_f64 | rdist.sf |
| scifort_real_reductions_bridge | values_log_softmax_1d |  |  | scifort_log_softmax_1d_f64 |  | real_reductions.log_softmax_1d |
| scifort_real_reductions_bridge | values_log_softmax_2d |  |  | scifort_log_softmax_2d_f64 |  | real_reductions.log_softmax_2d |
| scifort_real_reductions_bridge | values_log_softmax_axes_10d |  |  | scifort_log_softmax_axes_10d_f64 |  | real_reductions.log_softmax_axes_10d |
| scifort_real_reductions_bridge | values_log_softmax_axes_11d |  |  | scifort_log_softmax_axes_11d_f64 |  | real_reductions.log_softmax_axes_11d |
| scifort_real_reductions_bridge | values_log_softmax_axes_12d |  |  | scifort_log_softmax_axes_12d_f64 |  | real_reductions.log_softmax_axes_12d |
| scifort_real_reductions_bridge | values_log_softmax_axes_13d |  |  | scifort_log_softmax_axes_13d_f64 |  | real_reductions.log_softmax_axes_13d |
| scifort_real_reductions_bridge | values_log_softmax_axes_14d |  |  | scifort_log_softmax_axes_14d_f64 |  | real_reductions.log_softmax_axes_14d |
| scifort_real_reductions_bridge | values_log_softmax_axes_15d |  |  | scifort_log_softmax_axes_15d_f64 |  | real_reductions.log_softmax_axes_15d |
| scifort_real_reductions_bridge | values_log_softmax_axes_2d |  |  | scifort_log_softmax_axes_2d_f64 |  | real_reductions.log_softmax_axes_2d |
| scifort_real_reductions_bridge | values_log_softmax_axes_3d |  |  | scifort_log_softmax_axes_3d_f64 |  | real_reductions.log_softmax_axes_3d |
| scifort_real_reductions_bridge | values_log_softmax_axes_4d |  |  | scifort_log_softmax_axes_4d_f64 |  | real_reductions.log_softmax_axes_4d |
| scifort_real_reductions_bridge | values_log_softmax_axes_5d |  |  | scifort_log_softmax_axes_5d_f64 |  | real_reductions.log_softmax_axes_5d |
| scifort_real_reductions_bridge | values_log_softmax_axes_6d |  |  | scifort_log_softmax_axes_6d_f64 |  | real_reductions.log_softmax_axes_6d |
| scifort_real_reductions_bridge | values_log_softmax_axes_7d |  |  | scifort_log_softmax_axes_7d_f64 |  | real_reductions.log_softmax_axes_7d |
| scifort_real_reductions_bridge | values_log_softmax_axes_8d |  |  | scifort_log_softmax_axes_8d_f64 |  | real_reductions.log_softmax_axes_8d |
| scifort_real_reductions_bridge | values_log_softmax_axes_9d |  |  | scifort_log_softmax_axes_9d_f64 |  | real_reductions.log_softmax_axes_9d |
| scifort_real_reductions_bridge | values_logsumexp_1d |  |  | scifort_logsumexp_1d_f64 |  | real_reductions.logsumexp_1d |
| scifort_real_reductions_bridge | values_logsumexp_2d_all |  |  | scifort_logsumexp_2d_all_f64 |  | real_reductions.logsumexp_2d_all |
| scifort_real_reductions_bridge | values_logsumexp_2d_columns |  |  | scifort_logsumexp_2d_columns_f64 |  | real_reductions.logsumexp_2d_columns |
| scifort_real_reductions_bridge | values_logsumexp_2d_rows |  |  | scifort_logsumexp_2d_rows_f64 |  | real_reductions.logsumexp_2d_rows |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_10d |  |  | scifort_logsumexp_keepdims_10d_f64 |  | real_reductions.logsumexp_keepdims_10d |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_11d |  |  | scifort_logsumexp_keepdims_11d_f64 |  | real_reductions.logsumexp_keepdims_11d |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_12d |  |  | scifort_logsumexp_keepdims_12d_f64 |  | real_reductions.logsumexp_keepdims_12d |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_13d |  |  | scifort_logsumexp_keepdims_13d_f64 |  | real_reductions.logsumexp_keepdims_13d |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_14d |  |  | scifort_logsumexp_keepdims_14d_f64 |  | real_reductions.logsumexp_keepdims_14d |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_15d |  |  | scifort_logsumexp_keepdims_15d_f64 |  | real_reductions.logsumexp_keepdims_15d |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_2d |  |  | scifort_logsumexp_keepdims_2d_f64 |  | real_reductions.logsumexp_keepdims_2d |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_3d |  |  | scifort_logsumexp_keepdims_3d_f64 |  | real_reductions.logsumexp_keepdims_3d |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_4d |  |  | scifort_logsumexp_keepdims_4d_f64 |  | real_reductions.logsumexp_keepdims_4d |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_5d |  |  | scifort_logsumexp_keepdims_5d_f64 |  | real_reductions.logsumexp_keepdims_5d |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_6d |  |  | scifort_logsumexp_keepdims_6d_f64 |  | real_reductions.logsumexp_keepdims_6d |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_7d |  |  | scifort_logsumexp_keepdims_7d_f64 |  | real_reductions.logsumexp_keepdims_7d |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_8d |  |  | scifort_logsumexp_keepdims_8d_f64 |  | real_reductions.logsumexp_keepdims_8d |
| scifort_real_reductions_bridge | values_logsumexp_keepdims_9d |  |  | scifort_logsumexp_keepdims_9d_f64 |  | real_reductions.logsumexp_keepdims_9d |
| scifort_real_reductions_bridge | values_logsumexp_signed_1d |  |  | scifort_logsumexp_signed_1d_f64 |  | real_reductions.logsumexp_signed_1d |
| scifort_real_reductions_bridge | values_logsumexp_signed_2d_all |  |  | scifort_logsumexp_signed_2d_all_f64 |  | real_reductions.logsumexp_signed_2d_all |
| scifort_real_reductions_bridge | values_logsumexp_signed_2d_columns |  |  | scifort_logsumexp_signed_2d_columns_f64 |  | real_reductions.logsumexp_signed_2d_columns |
| scifort_real_reductions_bridge | values_logsumexp_signed_2d_rows |  |  | scifort_logsumexp_signed_2d_rows_f64 |  | real_reductions.logsumexp_signed_2d_rows |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_10d |  |  | scifort_logsumexp_signed_keepdims_10d_f64 |  | real_reductions.logsumexp_signed_keepdims_10d |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_11d |  |  | scifort_logsumexp_signed_keepdims_11d_f64 |  | real_reductions.logsumexp_signed_keepdims_11d |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_12d |  |  | scifort_logsumexp_signed_keepdims_12d_f64 |  | real_reductions.logsumexp_signed_keepdims_12d |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_13d |  |  | scifort_logsumexp_signed_keepdims_13d_f64 |  | real_reductions.logsumexp_signed_keepdims_13d |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_14d |  |  | scifort_logsumexp_signed_keepdims_14d_f64 |  | real_reductions.logsumexp_signed_keepdims_14d |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_15d |  |  | scifort_logsumexp_signed_keepdims_15d_f64 |  | real_reductions.logsumexp_signed_keepdims_15d |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_2d |  |  | scifort_logsumexp_signed_keepdims_2d_f64 |  | real_reductions.logsumexp_signed_keepdims_2d |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_3d |  |  | scifort_logsumexp_signed_keepdims_3d_f64 |  | real_reductions.logsumexp_signed_keepdims_3d |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_4d |  |  | scifort_logsumexp_signed_keepdims_4d_f64 |  | real_reductions.logsumexp_signed_keepdims_4d |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_5d |  |  | scifort_logsumexp_signed_keepdims_5d_f64 |  | real_reductions.logsumexp_signed_keepdims_5d |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_6d |  |  | scifort_logsumexp_signed_keepdims_6d_f64 |  | real_reductions.logsumexp_signed_keepdims_6d |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_7d |  |  | scifort_logsumexp_signed_keepdims_7d_f64 |  | real_reductions.logsumexp_signed_keepdims_7d |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_8d |  |  | scifort_logsumexp_signed_keepdims_8d_f64 |  | real_reductions.logsumexp_signed_keepdims_8d |
| scifort_real_reductions_bridge | values_logsumexp_signed_keepdims_9d |  |  | scifort_logsumexp_signed_keepdims_9d_f64 |  | real_reductions.logsumexp_signed_keepdims_9d |
| scifort_real_reductions_bridge | values_softmax_1d |  |  | scifort_softmax_1d_f64 |  | real_reductions.softmax_1d |
| scifort_real_reductions_bridge | values_softmax_2d |  |  | scifort_softmax_2d_f64 |  | real_reductions.softmax_2d |
| scifort_real_reductions_bridge | values_softmax_axes_10d |  |  | scifort_softmax_axes_10d_f64 |  | real_reductions.softmax_axes_10d |
| scifort_real_reductions_bridge | values_softmax_axes_11d |  |  | scifort_softmax_axes_11d_f64 |  | real_reductions.softmax_axes_11d |
| scifort_real_reductions_bridge | values_softmax_axes_12d |  |  | scifort_softmax_axes_12d_f64 |  | real_reductions.softmax_axes_12d |
| scifort_real_reductions_bridge | values_softmax_axes_13d |  |  | scifort_softmax_axes_13d_f64 |  | real_reductions.softmax_axes_13d |
| scifort_real_reductions_bridge | values_softmax_axes_14d |  |  | scifort_softmax_axes_14d_f64 |  | real_reductions.softmax_axes_14d |
| scifort_real_reductions_bridge | values_softmax_axes_15d |  |  | scifort_softmax_axes_15d_f64 |  | real_reductions.softmax_axes_15d |
| scifort_real_reductions_bridge | values_softmax_axes_2d |  |  | scifort_softmax_axes_2d_f64 |  | real_reductions.softmax_axes_2d |
| scifort_real_reductions_bridge | values_softmax_axes_3d |  |  | scifort_softmax_axes_3d_f64 |  | real_reductions.softmax_axes_3d |
| scifort_real_reductions_bridge | values_softmax_axes_4d |  |  | scifort_softmax_axes_4d_f64 |  | real_reductions.softmax_axes_4d |
| scifort_real_reductions_bridge | values_softmax_axes_5d |  |  | scifort_softmax_axes_5d_f64 |  | real_reductions.softmax_axes_5d |
| scifort_real_reductions_bridge | values_softmax_axes_6d |  |  | scifort_softmax_axes_6d_f64 |  | real_reductions.softmax_axes_6d |
| scifort_real_reductions_bridge | values_softmax_axes_7d |  |  | scifort_softmax_axes_7d_f64 |  | real_reductions.softmax_axes_7d |
| scifort_real_reductions_bridge | values_softmax_axes_8d |  |  | scifort_softmax_axes_8d_f64 |  | real_reductions.softmax_axes_8d |
| scifort_real_reductions_bridge | values_softmax_axes_9d |  |  | scifort_softmax_axes_9d_f64 |  | real_reductions.softmax_axes_9d |
| scifort_recipinvgauss_probability_bridge | recipinvgauss_cdf | scifort_recipinvgauss_cdf_f64 | scifort_recipinvgauss_cdf_vec_f64 |  | scifort_recipinvgauss_cdf_elementwise_f64 | recipinvgauss.cdf |
| scifort_recipinvgauss_probability_bridge | recipinvgauss_isf | scifort_recipinvgauss_isf_f64 | scifort_recipinvgauss_isf_vec_f64 |  | scifort_recipinvgauss_isf_elementwise_f64 | recipinvgauss.isf |
| scifort_recipinvgauss_probability_bridge | recipinvgauss_logcdf | scifort_recipinvgauss_logcdf_f64 | scifort_recipinvgauss_logcdf_vec_f64 |  | scifort_recipinvgauss_logcdf_elementwise_f64 | recipinvgauss.logcdf |
| scifort_recipinvgauss_probability_bridge | recipinvgauss_logpdf | scifort_recipinvgauss_logpdf_f64 | scifort_recipinvgauss_logpdf_vec_f64 |  | scifort_recipinvgauss_logpdf_elementwise_f64 | recipinvgauss.logpdf |
| scifort_recipinvgauss_probability_bridge | recipinvgauss_logsf | scifort_recipinvgauss_logsf_f64 | scifort_recipinvgauss_logsf_vec_f64 |  | scifort_recipinvgauss_logsf_elementwise_f64 | recipinvgauss.logsf |
| scifort_recipinvgauss_probability_bridge | recipinvgauss_pdf | scifort_recipinvgauss_pdf_f64 | scifort_recipinvgauss_pdf_vec_f64 |  | scifort_recipinvgauss_pdf_elementwise_f64 | recipinvgauss.pdf |
| scifort_recipinvgauss_probability_bridge | recipinvgauss_ppf | scifort_recipinvgauss_ppf_f64 | scifort_recipinvgauss_ppf_vec_f64 |  | scifort_recipinvgauss_ppf_elementwise_f64 | recipinvgauss.ppf |
| scifort_recipinvgauss_probability_bridge | recipinvgauss_sf | scifort_recipinvgauss_sf_f64 | scifort_recipinvgauss_sf_vec_f64 |  | scifort_recipinvgauss_sf_elementwise_f64 | recipinvgauss.sf |
| scifort_rel_breitwigner_probability_bridge | rel_breitwigner_cdf | scifort_rel_breitwigner_cdf_f64 | scifort_rel_breitwigner_cdf_vec_f64 |  | scifort_rel_breitwigner_cdf_elementwise_f64 | rel_breitwigner.cdf |
| scifort_rel_breitwigner_probability_bridge | rel_breitwigner_isf | scifort_rel_breitwigner_isf_f64 | scifort_rel_breitwigner_isf_vec_f64 |  | scifort_rel_breitwigner_isf_elementwise_f64 | rel_breitwigner.isf |
| scifort_rel_breitwigner_probability_bridge | rel_breitwigner_logcdf | scifort_rel_breitwigner_logcdf_f64 | scifort_rel_breitwigner_logcdf_vec_f64 |  | scifort_rel_breitwigner_logcdf_elementwise_f64 | rel_breitwigner.logcdf |
| scifort_rel_breitwigner_probability_bridge | rel_breitwigner_logpdf | scifort_rel_breitwigner_logpdf_f64 | scifort_rel_breitwigner_logpdf_vec_f64 |  | scifort_rel_breitwigner_logpdf_elementwise_f64 | rel_breitwigner.logpdf |
| scifort_rel_breitwigner_probability_bridge | rel_breitwigner_logsf | scifort_rel_breitwigner_logsf_f64 | scifort_rel_breitwigner_logsf_vec_f64 |  | scifort_rel_breitwigner_logsf_elementwise_f64 | rel_breitwigner.logsf |
| scifort_rel_breitwigner_probability_bridge | rel_breitwigner_pdf | scifort_rel_breitwigner_pdf_f64 | scifort_rel_breitwigner_pdf_vec_f64 |  | scifort_rel_breitwigner_pdf_elementwise_f64 | rel_breitwigner.pdf |
| scifort_rel_breitwigner_probability_bridge | rel_breitwigner_ppf | scifort_rel_breitwigner_ppf_f64 | scifort_rel_breitwigner_ppf_vec_f64 |  | scifort_rel_breitwigner_ppf_elementwise_f64 | rel_breitwigner.ppf |
| scifort_rel_breitwigner_probability_bridge | rel_breitwigner_sf | scifort_rel_breitwigner_sf_f64 | scifort_rel_breitwigner_sf_vec_f64 |  | scifort_rel_breitwigner_sf_elementwise_f64 | rel_breitwigner.sf |
| scifort_resampling_bridge | helpers_generate |  |  | scifort_resampling_generate_f64 |  | resampling_helpers.generate |
| scifort_resampling_bridge | helpers_pvalue_one |  |  | scifort_resampling_pvalue_one_f64 |  | resampling_helpers.pvalue_one |
| scifort_resampling_bridge | helpers_pvalue_two |  |  | scifort_resampling_pvalue_two_f64 |  | resampling_helpers.pvalue_two |
| scifort_resampling_bridge | helpers_statistic |  |  | scifort_resampling_statistic_f64 |  | resampling_helpers.statistic |
| scifort_resampling_bridge | slices_bootstrap_one |  |  | scifort_bootstrap_one_slices_f64 |  | resampling_slices.bootstrap_one |
| scifort_resampling_bridge | slices_bootstrap_two |  |  | scifort_bootstrap_two_slices_f64 |  | resampling_slices.bootstrap_two |
| scifort_resampling_bridge | slices_monte_carlo_one |  |  | scifort_monte_carlo_one_slices_f64 |  | resampling_slices.monte_carlo_one |
| scifort_resampling_bridge | slices_monte_carlo_two |  |  | scifort_monte_carlo_two_slices_f64 |  | resampling_slices.monte_carlo_two |
| scifort_resampling_bridge | slices_permutation_test |  |  | scifort_permutation_test_slices_f64 |  | resampling_slices.permutation_test |
| scifort_resampling_bridge | slices_power_one |  |  | scifort_power_one_slices_f64 |  | resampling_slices.power_one |
| scifort_resampling_bridge | slices_power_two |  |  | scifort_power_two_slices_f64 |  | resampling_slices.power_two |
| scifort_resampling_callbacks_bridge | callbacks_bootstrap_one |  |  | scifort_bootstrap_one_callback_slices_f64 |  | resampling_callbacks.bootstrap_one |
| scifort_resampling_callbacks_bridge | callbacks_bootstrap_percentile |  |  | scifort_bootstrap_percentile_callback_slices_f64 |  | resampling_callbacks.bootstrap_percentile |
| scifort_resampling_callbacks_bridge | callbacks_bootstrap_two |  |  | scifort_bootstrap_two_callback_slices_f64 |  | resampling_callbacks.bootstrap_two |
| scifort_resampling_callbacks_bridge | callbacks_permutation_test |  |  | scifort_permutation_test_callback_slices_f64 |  | resampling_callbacks.permutation_test |
| scifort_resampling_simulation_bridge | simulation_monte_carlo_one |  |  | scifort_monte_carlo_one_callbacks_f64 |  | resampling_simulation_callbacks.monte_carlo_one |
| scifort_resampling_simulation_bridge | simulation_monte_carlo_two |  |  | scifort_monte_carlo_two_callbacks_f64 |  | resampling_simulation_callbacks.monte_carlo_two |
| scifort_resampling_simulation_bridge | simulation_power_one |  |  | scifort_power_one_callbacks_f64 |  | resampling_simulation_callbacks.power_one |
| scifort_resampling_simulation_bridge | simulation_power_two |  |  | scifort_power_two_callbacks_f64 |  | resampling_simulation_callbacks.power_two |
| scifort_rice_probability_bridge | rice_cdf | scifort_rice_cdf_f64 | scifort_rice_cdf_vec_f64 |  | scifort_rice_cdf_elementwise_f64 | rice.cdf |
| scifort_rice_probability_bridge | rice_isf | scifort_rice_isf_f64 | scifort_rice_isf_vec_f64 |  | scifort_rice_isf_elementwise_f64 | rice.isf |
| scifort_rice_probability_bridge | rice_logcdf | scifort_rice_logcdf_f64 | scifort_rice_logcdf_vec_f64 |  | scifort_rice_logcdf_elementwise_f64 | rice.logcdf |
| scifort_rice_probability_bridge | rice_logpdf | scifort_rice_logpdf_f64 | scifort_rice_logpdf_vec_f64 |  | scifort_rice_logpdf_elementwise_f64 | rice.logpdf |
| scifort_rice_probability_bridge | rice_logsf | scifort_rice_logsf_f64 | scifort_rice_logsf_vec_f64 |  | scifort_rice_logsf_elementwise_f64 | rice.logsf |
| scifort_rice_probability_bridge | rice_pdf | scifort_rice_pdf_f64 | scifort_rice_pdf_vec_f64 |  | scifort_rice_pdf_elementwise_f64 | rice.pdf |
| scifort_rice_probability_bridge | rice_ppf | scifort_rice_ppf_f64 | scifort_rice_ppf_vec_f64 |  | scifort_rice_ppf_elementwise_f64 | rice.ppf |
| scifort_rice_probability_bridge | rice_sf | scifort_rice_sf_f64 | scifort_rice_sf_vec_f64 |  | scifort_rice_sf_elementwise_f64 | rice.sf |
| scifort_sampling_bridge | sample_alpha |  |  | scifort_alpha_rvs_array_f64 |  | sampling_bridge.alpha |
| scifort_sampling_bridge | sample_anglit |  |  | scifort_anglit_rvs_array_f64 |  | sampling_bridge.anglit |
| scifort_sampling_bridge | sample_arcsine |  |  | scifort_arcsine_rvs_array_f64 |  | sampling_bridge.arcsine |
| scifort_sampling_bridge | sample_argus |  |  | scifort_argus_rvs_array_f64 |  | sampling_bridge.argus |
| scifort_sampling_bridge | sample_bernoulli |  |  | scifort_bernoulli_rvs_array_f64 |  | sampling_bridge.bernoulli |
| scifort_sampling_bridge | sample_beta |  |  | scifort_beta_rvs_array_f64 |  | sampling_bridge.beta |
| scifort_sampling_bridge | sample_betabinom |  |  | scifort_betabinom_rvs_array_f64 |  | sampling_bridge.betabinom |
| scifort_sampling_bridge | sample_betanbinom |  |  | scifort_betanbinom_rvs_array_f64 |  | sampling_bridge.betanbinom |
| scifort_sampling_bridge | sample_betaprime |  |  | scifort_betaprime_rvs_array_f64 |  | sampling_bridge.betaprime |
| scifort_sampling_bridge | sample_binomial |  |  | scifort_binomial_rvs_array_f64 |  | sampling_bridge.binomial |
| scifort_sampling_bridge | sample_boltzmann |  |  | scifort_boltzmann_rvs_array_f64 |  | sampling_bridge.boltzmann |
| scifort_sampling_bridge | sample_bradford |  |  | scifort_bradford_rvs_array_f64 |  | sampling_bridge.bradford |
| scifort_sampling_bridge | sample_burr |  |  | scifort_burr_rvs_array_f64 |  | sampling_bridge.burr |
| scifort_sampling_bridge | sample_burr12 |  |  | scifort_burr12_rvs_array_f64 |  | sampling_bridge.burr12 |
| scifort_sampling_bridge | sample_cauchy |  |  | scifort_cauchy_rvs_array_f64 |  | sampling_bridge.cauchy |
| scifort_sampling_bridge | sample_chi |  |  | scifort_chi_rvs_array_f64 |  | sampling_bridge.chi |
| scifort_sampling_bridge | sample_chi2 |  |  | scifort_chi2_rvs_array_f64 |  | sampling_bridge.chi2 |
| scifort_sampling_bridge | sample_cosine |  |  | scifort_cosine_rvs_array_f64 |  | sampling_bridge.cosine |
| scifort_sampling_bridge | sample_crystalball |  |  | scifort_crystalball_rvs_array_f64 |  | sampling_bridge.crystalball |
| scifort_sampling_bridge | sample_dgamma |  |  | scifort_dgamma_rvs_array_f64 |  | sampling_bridge.dgamma |
| scifort_sampling_bridge | sample_dlaplace |  |  | scifort_dlaplace_rvs_array_f64 |  | sampling_bridge.dlaplace |
| scifort_sampling_bridge | sample_dpareto_lognorm |  |  | scifort_dpareto_lognorm_rvs_array_f64 |  | sampling_bridge.dpareto_lognorm |
| scifort_sampling_bridge | sample_dweibull |  |  | scifort_dweibull_rvs_array_f64 |  | sampling_bridge.dweibull |
| scifort_sampling_bridge | sample_erlang |  |  | scifort_erlang_rvs_array_f64 |  | sampling_bridge.erlang |
| scifort_sampling_bridge | sample_exponential |  |  | scifort_exponential_rvs_array_f64 |  | sampling_bridge.exponential |
| scifort_sampling_bridge | sample_exponnorm |  |  | scifort_exponnorm_rvs_array_f64 |  | sampling_bridge.exponnorm |
| scifort_sampling_bridge | sample_exponpow |  |  | scifort_exponpow_rvs_array_f64 |  | sampling_bridge.exponpow |
| scifort_sampling_bridge | sample_exponweib |  |  | scifort_exponweib_rvs_array_f64 |  | sampling_bridge.exponweib |
| scifort_sampling_bridge | sample_f |  |  | scifort_f_rvs_array_f64 |  | sampling_bridge.f |
| scifort_sampling_bridge | sample_fatiguelife |  |  | scifort_fatiguelife_rvs_array_f64 |  | sampling_bridge.fatiguelife |
| scifort_sampling_bridge | sample_fisk |  |  | scifort_fisk_rvs_array_f64 |  | sampling_bridge.fisk |
| scifort_sampling_bridge | sample_foldcauchy |  |  | scifort_foldcauchy_rvs_array_f64 |  | sampling_bridge.foldcauchy |
| scifort_sampling_bridge | sample_foldnorm |  |  | scifort_foldnorm_rvs_array_f64 |  | sampling_bridge.foldnorm |
| scifort_sampling_bridge | sample_gamma |  |  | scifort_gamma_rvs_array_f64 |  | sampling_bridge.gamma |
| scifort_sampling_bridge | sample_gausshyper |  |  | scifort_gausshyper_rvs_array_f64 |  | sampling_bridge.gausshyper |
| scifort_sampling_bridge | sample_genexpon |  |  | scifort_genexpon_rvs_array_f64 |  | sampling_bridge.genexpon |
| scifort_sampling_bridge | sample_genextreme |  |  | scifort_genextreme_rvs_array_f64 |  | sampling_bridge.genextreme |
| scifort_sampling_bridge | sample_gengamma |  |  | scifort_gengamma_rvs_array_f64 |  | sampling_bridge.gengamma |
| scifort_sampling_bridge | sample_genhalflogistic |  |  | scifort_genhalflogistic_rvs_array_f64 |  | sampling_bridge.genhalflogistic |
| scifort_sampling_bridge | sample_genhyperbolic |  |  | scifort_genhyperbolic_rvs_array_f64 |  | sampling_bridge.genhyperbolic |
| scifort_sampling_bridge | sample_geninvgauss |  |  | scifort_geninvgauss_rvs_array_f64 |  | sampling_bridge.geninvgauss |
| scifort_sampling_bridge | sample_genlogistic |  |  | scifort_genlogistic_rvs_array_f64 |  | sampling_bridge.genlogistic |
| scifort_sampling_bridge | sample_gennorm |  |  | scifort_gennorm_rvs_array_f64 |  | sampling_bridge.gennorm |
| scifort_sampling_bridge | sample_genpareto |  |  | scifort_genpareto_rvs_array_f64 |  | sampling_bridge.genpareto |
| scifort_sampling_bridge | sample_geometric |  |  | scifort_geometric_rvs_array_f64 |  | sampling_bridge.geometric |
| scifort_sampling_bridge | sample_gibrat |  |  | scifort_gibrat_rvs_array_f64 |  | sampling_bridge.gibrat |
| scifort_sampling_bridge | sample_gompertz |  |  | scifort_gompertz_rvs_array_f64 |  | sampling_bridge.gompertz |
| scifort_sampling_bridge | sample_gumbel_l |  |  | scifort_gumbel_l_rvs_array_f64 |  | sampling_bridge.gumbel_l |
| scifort_sampling_bridge | sample_gumbel_r |  |  | scifort_gumbel_r_rvs_array_f64 |  | sampling_bridge.gumbel_r |
| scifort_sampling_bridge | sample_halfcauchy |  |  | scifort_halfcauchy_rvs_array_f64 |  | sampling_bridge.halfcauchy |
| scifort_sampling_bridge | sample_halfgennorm |  |  | scifort_halfgennorm_rvs_array_f64 |  | sampling_bridge.halfgennorm |
| scifort_sampling_bridge | sample_halflogistic |  |  | scifort_halflogistic_rvs_array_f64 |  | sampling_bridge.halflogistic |
| scifort_sampling_bridge | sample_halfnorm |  |  | scifort_halfnorm_rvs_array_f64 |  | sampling_bridge.halfnorm |
| scifort_sampling_bridge | sample_hypergeom |  |  | scifort_hypergeom_rvs_array_f64 |  | sampling_bridge.hypergeom |
| scifort_sampling_bridge | sample_hypsecant |  |  | scifort_hypsecant_rvs_array_f64 |  | sampling_bridge.hypsecant |
| scifort_sampling_bridge | sample_invgamma |  |  | scifort_invgamma_rvs_array_f64 |  | sampling_bridge.invgamma |
| scifort_sampling_bridge | sample_invgauss |  |  | scifort_invgauss_rvs_array_f64 |  | sampling_bridge.invgauss |
| scifort_sampling_bridge | sample_invweibull |  |  | scifort_invweibull_rvs_array_f64 |  | sampling_bridge.invweibull |
| scifort_sampling_bridge | sample_irwinhall |  |  | scifort_irwinhall_rvs_array_f64 |  | sampling_bridge.irwinhall |
| scifort_sampling_bridge | sample_jf_skew_t |  |  | scifort_jf_skew_t_rvs_array_f64 |  | sampling_bridge.jf_skew_t |
| scifort_sampling_bridge | sample_johnsonsb |  |  | scifort_johnsonsb_rvs_array_f64 |  | sampling_bridge.johnsonsb |
| scifort_sampling_bridge | sample_johnsonsu |  |  | scifort_johnsonsu_rvs_array_f64 |  | sampling_bridge.johnsonsu |
| scifort_sampling_bridge | sample_kappa3 |  |  | scifort_kappa3_rvs_array_f64 |  | sampling_bridge.kappa3 |
| scifort_sampling_bridge | sample_kappa4 |  |  | scifort_kappa4_rvs_array_f64 |  | sampling_bridge.kappa4 |
| scifort_sampling_bridge | sample_ksone |  |  | scifort_ksone_rvs_array_f64 |  | sampling_bridge.ksone |
| scifort_sampling_bridge | sample_kstwo |  |  | scifort_kstwo_rvs_array_f64 |  | sampling_bridge.kstwo |
| scifort_sampling_bridge | sample_kstwobign |  |  | scifort_kstwobign_rvs_array_f64 |  | sampling_bridge.kstwobign |
| scifort_sampling_bridge | sample_landau |  |  | scifort_landau_rvs_array_f64 |  | sampling_bridge.landau |
| scifort_sampling_bridge | sample_laplace |  |  | scifort_laplace_rvs_array_f64 |  | sampling_bridge.laplace |
| scifort_sampling_bridge | sample_laplace_asymmetric |  |  | scifort_laplace_asymmetric_rvs_array_f64 |  | sampling_bridge.laplace_asymmetric |
| scifort_sampling_bridge | sample_levy |  |  | scifort_levy_rvs_array_f64 |  | sampling_bridge.levy |
| scifort_sampling_bridge | sample_levy_l |  |  | scifort_levy_l_rvs_array_f64 |  | sampling_bridge.levy_l |
| scifort_sampling_bridge | sample_levy_stable |  |  | scifort_levy_stable_rvs_array_f64 |  | sampling_bridge.levy_stable |
| scifort_sampling_bridge | sample_loggamma |  |  | scifort_loggamma_rvs_array_f64 |  | sampling_bridge.loggamma |
| scifort_sampling_bridge | sample_logistic |  |  | scifort_logistic_rvs_array_f64 |  | sampling_bridge.logistic |
| scifort_sampling_bridge | sample_loglaplace |  |  | scifort_loglaplace_rvs_array_f64 |  | sampling_bridge.loglaplace |
| scifort_sampling_bridge | sample_lognormal |  |  | scifort_lognormal_rvs_array_f64 |  | sampling_bridge.lognormal |
| scifort_sampling_bridge | sample_logser |  |  | scifort_logser_rvs_array_f64 |  | sampling_bridge.logser |
| scifort_sampling_bridge | sample_loguniform |  |  | scifort_loguniform_rvs_array_f64 |  | sampling_bridge.loguniform |
| scifort_sampling_bridge | sample_lomax |  |  | scifort_lomax_rvs_array_f64 |  | sampling_bridge.lomax |
| scifort_sampling_bridge | sample_maxwell |  |  | scifort_maxwell_rvs_array_f64 |  | sampling_bridge.maxwell |
| scifort_sampling_bridge | sample_mielke |  |  | scifort_mielke_rvs_array_f64 |  | sampling_bridge.mielke |
| scifort_sampling_bridge | sample_moyal |  |  | scifort_moyal_rvs_array_f64 |  | sampling_bridge.moyal |
| scifort_sampling_bridge | sample_nakagami |  |  | scifort_nakagami_rvs_array_f64 |  | sampling_bridge.nakagami |
| scifort_sampling_bridge | sample_ncf |  |  | scifort_ncf_rvs_array_f64 |  | sampling_bridge.ncf |
| scifort_sampling_bridge | sample_nchypergeom_fisher |  |  | scifort_nchypergeom_fisher_rvs_array_f64 |  | sampling_bridge.nchypergeom_fisher |
| scifort_sampling_bridge | sample_nchypergeom_wallenius |  |  | scifort_nchypergeom_wallenius_rvs_array_f64 |  | sampling_bridge.nchypergeom_wallenius |
| scifort_sampling_bridge | sample_nct |  |  | scifort_nct_rvs_array_f64 |  | sampling_bridge.nct |
| scifort_sampling_bridge | sample_ncx2 |  |  | scifort_ncx2_rvs_array_f64 |  | sampling_bridge.ncx2 |
| scifort_sampling_bridge | sample_negative_binomial |  |  | scifort_negative_binomial_rvs_array_f64 |  | sampling_bridge.negative_binomial |
| scifort_sampling_bridge | sample_nhypergeom |  |  | scifort_nhypergeom_rvs_array_f64 |  | sampling_bridge.nhypergeom |
| scifort_sampling_bridge | sample_normal |  |  | scifort_normal_rvs_array_f64 |  | sampling_bridge.normal |
| scifort_sampling_bridge | sample_norminvgauss |  |  | scifort_norminvgauss_rvs_array_f64 |  | sampling_bridge.norminvgauss |
| scifort_sampling_bridge | sample_pareto |  |  | scifort_pareto_rvs_array_f64 |  | sampling_bridge.pareto |
| scifort_sampling_bridge | sample_pearson3 |  |  | scifort_pearson3_rvs_array_f64 |  | sampling_bridge.pearson3 |
| scifort_sampling_bridge | sample_planck |  |  | scifort_planck_rvs_array_f64 |  | sampling_bridge.planck |
| scifort_sampling_bridge | sample_poisson |  |  | scifort_poisson_rvs_array_f64 |  | sampling_bridge.poisson |
| scifort_sampling_bridge | sample_poisson_binom |  |  | scifort_poisson_binom_rvs_array_f64 |  | sampling_bridge.poisson_binom |
| scifort_sampling_bridge | sample_powerlaw |  |  | scifort_powerlaw_rvs_array_f64 |  | sampling_bridge.powerlaw |
| scifort_sampling_bridge | sample_powerlognorm |  |  | scifort_powerlognorm_rvs_array_f64 |  | sampling_bridge.powerlognorm |
| scifort_sampling_bridge | sample_powernorm |  |  | scifort_powernorm_rvs_array_f64 |  | sampling_bridge.powernorm |
| scifort_sampling_bridge | sample_randint |  |  | scifort_randint_rvs_array_f64 |  | sampling_bridge.randint |
| scifort_sampling_bridge | sample_rayleigh |  |  | scifort_rayleigh_rvs_array_f64 |  | sampling_bridge.rayleigh |
| scifort_sampling_bridge | sample_rdist |  |  | scifort_rdist_rvs_array_f64 |  | sampling_bridge.rdist |
| scifort_sampling_bridge | sample_recipinvgauss |  |  | scifort_recipinvgauss_rvs_array_f64 |  | sampling_bridge.recipinvgauss |
| scifort_sampling_bridge | sample_rel_breitwigner |  |  | scifort_rel_breitwigner_rvs_array_f64 |  | sampling_bridge.rel_breitwigner |
| scifort_sampling_bridge | sample_rice |  |  | scifort_rice_rvs_array_f64 |  | sampling_bridge.rice |
| scifort_sampling_bridge | sample_semicircular |  |  | scifort_semicircular_rvs_array_f64 |  | sampling_bridge.semicircular |
| scifort_sampling_bridge | sample_skellam |  |  | scifort_skellam_rvs_array_f64 |  | sampling_bridge.skellam |
| scifort_sampling_bridge | sample_skewcauchy |  |  | scifort_skewcauchy_rvs_array_f64 |  | sampling_bridge.skewcauchy |
| scifort_sampling_bridge | sample_skewnorm |  |  | scifort_skewnorm_rvs_array_f64 |  | sampling_bridge.skewnorm |
| scifort_sampling_bridge | sample_studentized_range |  |  | scifort_studentized_range_rvs_array_f64 |  | sampling_bridge.studentized_range |
| scifort_sampling_bridge | sample_t |  |  | scifort_t_rvs_array_f64 |  | sampling_bridge.t |
| scifort_sampling_bridge | sample_trapezoid |  |  | scifort_trapezoid_rvs_array_f64 |  | sampling_bridge.trapezoid |
| scifort_sampling_bridge | sample_triang |  |  | scifort_triang_rvs_array_f64 |  | sampling_bridge.triang |
| scifort_sampling_bridge | sample_truncexpon |  |  | scifort_truncexpon_rvs_array_f64 |  | sampling_bridge.truncexpon |
| scifort_sampling_bridge | sample_truncnorm |  |  | scifort_truncnorm_rvs_array_f64 |  | sampling_bridge.truncnorm |
| scifort_sampling_bridge | sample_truncpareto |  |  | scifort_truncpareto_rvs_array_f64 |  | sampling_bridge.truncpareto |
| scifort_sampling_bridge | sample_truncweibull_min |  |  | scifort_truncweibull_min_rvs_array_f64 |  | sampling_bridge.truncweibull_min |
| scifort_sampling_bridge | sample_tukeylambda |  |  | scifort_tukeylambda_rvs_array_f64 |  | sampling_bridge.tukeylambda |
| scifort_sampling_bridge | sample_uniform |  |  | scifort_uniform_rvs_array_f64 |  | sampling_bridge.uniform |
| scifort_sampling_bridge | sample_vonmises |  |  | scifort_vonmises_rvs_array_f64 |  | sampling_bridge.vonmises |
| scifort_sampling_bridge | sample_vonmises_line |  |  | scifort_vonmises_line_rvs_array_f64 |  | sampling_bridge.vonmises_line |
| scifort_sampling_bridge | sample_wald |  |  | scifort_wald_rvs_array_f64 |  | sampling_bridge.wald |
| scifort_sampling_bridge | sample_weibull |  |  | scifort_weibull_rvs_array_f64 |  | sampling_bridge.weibull |
| scifort_sampling_bridge | sample_weibull_max |  |  | scifort_weibull_max_rvs_array_f64 |  | sampling_bridge.weibull_max |
| scifort_sampling_bridge | sample_wrapcauchy |  |  | scifort_wrapcauchy_rvs_array_f64 |  | sampling_bridge.wrapcauchy |
| scifort_sampling_bridge | sample_yulesimon |  |  | scifort_yulesimon_rvs_array_f64 |  | sampling_bridge.yulesimon |
| scifort_sampling_bridge | sample_zipf |  |  | scifort_zipf_rvs_array_f64 |  | sampling_bridge.zipf |
| scifort_sampling_bridge | sample_zipfian |  |  | scifort_zipfian_rvs_array_f64 |  | sampling_bridge.zipfian |
| scifort_sampling_nd_bridge | sample_alpha_nd |  |  | scifort_alpha_rvs_nd_f64 |  | sampling_nd.alpha_nd |
| scifort_sampling_nd_bridge | sample_anglit_nd |  |  | scifort_anglit_rvs_nd_f64 |  | sampling_nd.anglit_nd |
| scifort_sampling_nd_bridge | sample_arcsine_nd |  |  | scifort_arcsine_rvs_nd_f64 |  | sampling_nd.arcsine_nd |
| scifort_sampling_nd_bridge | sample_argus_nd |  |  | scifort_argus_rvs_nd_f64 |  | sampling_nd.argus_nd |
| scifort_sampling_nd_bridge | sample_bernoulli_nd |  |  | scifort_bernoulli_rvs_nd_f64 |  | sampling_nd.bernoulli_nd |
| scifort_sampling_nd_bridge | sample_beta_nd |  |  | scifort_beta_rvs_nd_f64 |  | sampling_nd.beta_nd |
| scifort_sampling_nd_bridge | sample_betabinom_nd |  |  | scifort_betabinom_rvs_nd_f64 |  | sampling_nd.betabinom_nd |
| scifort_sampling_nd_bridge | sample_betanbinom_nd |  |  | scifort_betanbinom_rvs_nd_f64 |  | sampling_nd.betanbinom_nd |
| scifort_sampling_nd_bridge | sample_betaprime_nd |  |  | scifort_betaprime_rvs_nd_f64 |  | sampling_nd.betaprime_nd |
| scifort_sampling_nd_bridge | sample_binomial_nd |  |  | scifort_binomial_rvs_nd_f64 |  | sampling_nd.binomial_nd |
| scifort_sampling_nd_bridge | sample_boltzmann_nd |  |  | scifort_boltzmann_rvs_nd_f64 |  | sampling_nd.boltzmann_nd |
| scifort_sampling_nd_bridge | sample_bradford_nd |  |  | scifort_bradford_rvs_nd_f64 |  | sampling_nd.bradford_nd |
| scifort_sampling_nd_bridge | sample_burr12_nd |  |  | scifort_burr12_rvs_nd_f64 |  | sampling_nd.burr12_nd |
| scifort_sampling_nd_bridge | sample_burr_nd |  |  | scifort_burr_rvs_nd_f64 |  | sampling_nd.burr_nd |
| scifort_sampling_nd_bridge | sample_cauchy_nd |  |  | scifort_cauchy_rvs_nd_f64 |  | sampling_nd.cauchy_nd |
| scifort_sampling_nd_bridge | sample_chi2_nd |  |  | scifort_chi2_rvs_nd_f64 |  | sampling_nd.chi2_nd |
| scifort_sampling_nd_bridge | sample_chi_nd |  |  | scifort_chi_rvs_nd_f64 |  | sampling_nd.chi_nd |
| scifort_sampling_nd_bridge | sample_cosine_nd |  |  | scifort_cosine_rvs_nd_f64 |  | sampling_nd.cosine_nd |
| scifort_sampling_nd_bridge | sample_crystalball_nd |  |  | scifort_crystalball_rvs_nd_f64 |  | sampling_nd.crystalball_nd |
| scifort_sampling_nd_bridge | sample_dgamma_nd |  |  | scifort_dgamma_rvs_nd_f64 |  | sampling_nd.dgamma_nd |
| scifort_sampling_nd_bridge | sample_dlaplace_nd |  |  | scifort_dlaplace_rvs_nd_f64 |  | sampling_nd.dlaplace_nd |
| scifort_sampling_nd_bridge | sample_dpareto_lognorm_nd |  |  | scifort_dpareto_lognorm_rvs_nd_f64 |  | sampling_nd.dpareto_lognorm_nd |
| scifort_sampling_nd_bridge | sample_dweibull_nd |  |  | scifort_dweibull_rvs_nd_f64 |  | sampling_nd.dweibull_nd |
| scifort_sampling_nd_bridge | sample_erlang_nd |  |  | scifort_erlang_rvs_nd_f64 |  | sampling_nd.erlang_nd |
| scifort_sampling_nd_bridge | sample_exponential_nd |  |  | scifort_exponential_rvs_nd_f64 |  | sampling_nd.exponential_nd |
| scifort_sampling_nd_bridge | sample_exponnorm_nd |  |  | scifort_exponnorm_rvs_nd_f64 |  | sampling_nd.exponnorm_nd |
| scifort_sampling_nd_bridge | sample_exponpow_nd |  |  | scifort_exponpow_rvs_nd_f64 |  | sampling_nd.exponpow_nd |
| scifort_sampling_nd_bridge | sample_exponweib_nd |  |  | scifort_exponweib_rvs_nd_f64 |  | sampling_nd.exponweib_nd |
| scifort_sampling_nd_bridge | sample_f_nd |  |  | scifort_f_rvs_nd_f64 |  | sampling_nd.f_nd |
| scifort_sampling_nd_bridge | sample_fatiguelife_nd |  |  | scifort_fatiguelife_rvs_nd_f64 |  | sampling_nd.fatiguelife_nd |
| scifort_sampling_nd_bridge | sample_fisk_nd |  |  | scifort_fisk_rvs_nd_f64 |  | sampling_nd.fisk_nd |
| scifort_sampling_nd_bridge | sample_foldcauchy_nd |  |  | scifort_foldcauchy_rvs_nd_f64 |  | sampling_nd.foldcauchy_nd |
| scifort_sampling_nd_bridge | sample_foldnorm_nd |  |  | scifort_foldnorm_rvs_nd_f64 |  | sampling_nd.foldnorm_nd |
| scifort_sampling_nd_bridge | sample_gamma_nd |  |  | scifort_gamma_rvs_nd_f64 |  | sampling_nd.gamma_nd |
| scifort_sampling_nd_bridge | sample_gausshyper_nd |  |  | scifort_gausshyper_rvs_nd_f64 |  | sampling_nd.gausshyper_nd |
| scifort_sampling_nd_bridge | sample_genexpon_nd |  |  | scifort_genexpon_rvs_nd_f64 |  | sampling_nd.genexpon_nd |
| scifort_sampling_nd_bridge | sample_genextreme_nd |  |  | scifort_genextreme_rvs_nd_f64 |  | sampling_nd.genextreme_nd |
| scifort_sampling_nd_bridge | sample_gengamma_nd |  |  | scifort_gengamma_rvs_nd_f64 |  | sampling_nd.gengamma_nd |
| scifort_sampling_nd_bridge | sample_genhalflogistic_nd |  |  | scifort_genhalflogistic_rvs_nd_f64 |  | sampling_nd.genhalflogistic_nd |
| scifort_sampling_nd_bridge | sample_genhyperbolic_nd |  |  | scifort_genhyperbolic_rvs_nd_f64 |  | sampling_nd.genhyperbolic_nd |
| scifort_sampling_nd_bridge | sample_geninvgauss_nd |  |  | scifort_geninvgauss_rvs_nd_f64 |  | sampling_nd.geninvgauss_nd |
| scifort_sampling_nd_bridge | sample_genlogistic_nd |  |  | scifort_genlogistic_rvs_nd_f64 |  | sampling_nd.genlogistic_nd |
| scifort_sampling_nd_bridge | sample_gennorm_nd |  |  | scifort_gennorm_rvs_nd_f64 |  | sampling_nd.gennorm_nd |
| scifort_sampling_nd_bridge | sample_genpareto_nd |  |  | scifort_genpareto_rvs_nd_f64 |  | sampling_nd.genpareto_nd |
| scifort_sampling_nd_bridge | sample_geometric_nd |  |  | scifort_geometric_rvs_nd_f64 |  | sampling_nd.geometric_nd |
| scifort_sampling_nd_bridge | sample_gibrat_nd |  |  | scifort_gibrat_rvs_nd_f64 |  | sampling_nd.gibrat_nd |
| scifort_sampling_nd_bridge | sample_gompertz_nd |  |  | scifort_gompertz_rvs_nd_f64 |  | sampling_nd.gompertz_nd |
| scifort_sampling_nd_bridge | sample_gumbel_l_nd |  |  | scifort_gumbel_l_rvs_nd_f64 |  | sampling_nd.gumbel_l_nd |
| scifort_sampling_nd_bridge | sample_gumbel_r_nd |  |  | scifort_gumbel_r_rvs_nd_f64 |  | sampling_nd.gumbel_r_nd |
| scifort_sampling_nd_bridge | sample_halfcauchy_nd |  |  | scifort_halfcauchy_rvs_nd_f64 |  | sampling_nd.halfcauchy_nd |
| scifort_sampling_nd_bridge | sample_halfgennorm_nd |  |  | scifort_halfgennorm_rvs_nd_f64 |  | sampling_nd.halfgennorm_nd |
| scifort_sampling_nd_bridge | sample_halflogistic_nd |  |  | scifort_halflogistic_rvs_nd_f64 |  | sampling_nd.halflogistic_nd |
| scifort_sampling_nd_bridge | sample_halfnorm_nd |  |  | scifort_halfnorm_rvs_nd_f64 |  | sampling_nd.halfnorm_nd |
| scifort_sampling_nd_bridge | sample_hypergeom_nd |  |  | scifort_hypergeom_rvs_nd_f64 |  | sampling_nd.hypergeom_nd |
| scifort_sampling_nd_bridge | sample_hypsecant_nd |  |  | scifort_hypsecant_rvs_nd_f64 |  | sampling_nd.hypsecant_nd |
| scifort_sampling_nd_bridge | sample_invgamma_nd |  |  | scifort_invgamma_rvs_nd_f64 |  | sampling_nd.invgamma_nd |
| scifort_sampling_nd_bridge | sample_invgauss_nd |  |  | scifort_invgauss_rvs_nd_f64 |  | sampling_nd.invgauss_nd |
| scifort_sampling_nd_bridge | sample_invweibull_nd |  |  | scifort_invweibull_rvs_nd_f64 |  | sampling_nd.invweibull_nd |
| scifort_sampling_nd_bridge | sample_irwinhall_nd |  |  | scifort_irwinhall_rvs_nd_f64 |  | sampling_nd.irwinhall_nd |
| scifort_sampling_nd_bridge | sample_jf_skew_t_nd |  |  | scifort_jf_skew_t_rvs_nd_f64 |  | sampling_nd.jf_skew_t_nd |
| scifort_sampling_nd_bridge | sample_johnsonsb_nd |  |  | scifort_johnsonsb_rvs_nd_f64 |  | sampling_nd.johnsonsb_nd |
| scifort_sampling_nd_bridge | sample_johnsonsu_nd |  |  | scifort_johnsonsu_rvs_nd_f64 |  | sampling_nd.johnsonsu_nd |
| scifort_sampling_nd_bridge | sample_kappa3_nd |  |  | scifort_kappa3_rvs_nd_f64 |  | sampling_nd.kappa3_nd |
| scifort_sampling_nd_bridge | sample_kappa4_nd |  |  | scifort_kappa4_rvs_nd_f64 |  | sampling_nd.kappa4_nd |
| scifort_sampling_nd_bridge | sample_ksone_nd |  |  | scifort_ksone_rvs_nd_f64 |  | sampling_nd.ksone_nd |
| scifort_sampling_nd_bridge | sample_kstwo_nd |  |  | scifort_kstwo_rvs_nd_f64 |  | sampling_nd.kstwo_nd |
| scifort_sampling_nd_bridge | sample_kstwobign_nd |  |  | scifort_kstwobign_rvs_nd_f64 |  | sampling_nd.kstwobign_nd |
| scifort_sampling_nd_bridge | sample_landau_nd |  |  | scifort_landau_rvs_nd_f64 |  | sampling_nd.landau_nd |
| scifort_sampling_nd_bridge | sample_laplace_asymmetric_nd |  |  | scifort_laplace_asymmetric_rvs_nd_f64 |  | sampling_nd.laplace_asymmetric_nd |
| scifort_sampling_nd_bridge | sample_laplace_nd |  |  | scifort_laplace_rvs_nd_f64 |  | sampling_nd.laplace_nd |
| scifort_sampling_nd_bridge | sample_levy_l_nd |  |  | scifort_levy_l_rvs_nd_f64 |  | sampling_nd.levy_l_nd |
| scifort_sampling_nd_bridge | sample_levy_nd |  |  | scifort_levy_rvs_nd_f64 |  | sampling_nd.levy_nd |
| scifort_sampling_nd_bridge | sample_levy_stable_nd |  |  | scifort_levy_stable_rvs_nd_f64 |  | sampling_nd.levy_stable_nd |
| scifort_sampling_nd_bridge | sample_loggamma_nd |  |  | scifort_loggamma_rvs_nd_f64 |  | sampling_nd.loggamma_nd |
| scifort_sampling_nd_bridge | sample_logistic_nd |  |  | scifort_logistic_rvs_nd_f64 |  | sampling_nd.logistic_nd |
| scifort_sampling_nd_bridge | sample_loglaplace_nd |  |  | scifort_loglaplace_rvs_nd_f64 |  | sampling_nd.loglaplace_nd |
| scifort_sampling_nd_bridge | sample_lognormal_nd |  |  | scifort_lognormal_rvs_nd_f64 |  | sampling_nd.lognormal_nd |
| scifort_sampling_nd_bridge | sample_logser_nd |  |  | scifort_logser_rvs_nd_f64 |  | sampling_nd.logser_nd |
| scifort_sampling_nd_bridge | sample_loguniform_nd |  |  | scifort_loguniform_rvs_nd_f64 |  | sampling_nd.loguniform_nd |
| scifort_sampling_nd_bridge | sample_lomax_nd |  |  | scifort_lomax_rvs_nd_f64 |  | sampling_nd.lomax_nd |
| scifort_sampling_nd_bridge | sample_maxwell_nd |  |  | scifort_maxwell_rvs_nd_f64 |  | sampling_nd.maxwell_nd |
| scifort_sampling_nd_bridge | sample_mielke_nd |  |  | scifort_mielke_rvs_nd_f64 |  | sampling_nd.mielke_nd |
| scifort_sampling_nd_bridge | sample_moyal_nd |  |  | scifort_moyal_rvs_nd_f64 |  | sampling_nd.moyal_nd |
| scifort_sampling_nd_bridge | sample_nakagami_nd |  |  | scifort_nakagami_rvs_nd_f64 |  | sampling_nd.nakagami_nd |
| scifort_sampling_nd_bridge | sample_ncf_nd |  |  | scifort_ncf_rvs_nd_f64 |  | sampling_nd.ncf_nd |
| scifort_sampling_nd_bridge | sample_nchypergeom_fisher_nd |  |  | scifort_nchypergeom_fisher_rvs_nd_f64 |  | sampling_nd.nchypergeom_fisher_nd |
| scifort_sampling_nd_bridge | sample_nchypergeom_wallenius_nd |  |  | scifort_nchypergeom_wallenius_rvs_nd_f64 |  | sampling_nd.nchypergeom_wallenius_nd |
| scifort_sampling_nd_bridge | sample_nct_nd |  |  | scifort_nct_rvs_nd_f64 |  | sampling_nd.nct_nd |
| scifort_sampling_nd_bridge | sample_ncx2_nd |  |  | scifort_ncx2_rvs_nd_f64 |  | sampling_nd.ncx2_nd |
| scifort_sampling_nd_bridge | sample_negative_binomial_nd |  |  | scifort_negative_binomial_rvs_nd_f64 |  | sampling_nd.negative_binomial_nd |
| scifort_sampling_nd_bridge | sample_nhypergeom_nd |  |  | scifort_nhypergeom_rvs_nd_f64 |  | sampling_nd.nhypergeom_nd |
| scifort_sampling_nd_bridge | sample_normal_nd |  |  | scifort_normal_rvs_nd_f64 |  | sampling_nd.normal_nd |
| scifort_sampling_nd_bridge | sample_norminvgauss_nd |  |  | scifort_norminvgauss_rvs_nd_f64 |  | sampling_nd.norminvgauss_nd |
| scifort_sampling_nd_bridge | sample_pareto_nd |  |  | scifort_pareto_rvs_nd_f64 |  | sampling_nd.pareto_nd |
| scifort_sampling_nd_bridge | sample_pearson3_nd |  |  | scifort_pearson3_rvs_nd_f64 |  | sampling_nd.pearson3_nd |
| scifort_sampling_nd_bridge | sample_planck_nd |  |  | scifort_planck_rvs_nd_f64 |  | sampling_nd.planck_nd |
| scifort_sampling_nd_bridge | sample_poisson_binom_nd |  |  | scifort_poisson_binom_rvs_nd_f64 |  | sampling_nd.poisson_binom_nd |
| scifort_sampling_nd_bridge | sample_poisson_nd |  |  | scifort_poisson_rvs_nd_f64 |  | sampling_nd.poisson_nd |
| scifort_sampling_nd_bridge | sample_powerlaw_nd |  |  | scifort_powerlaw_rvs_nd_f64 |  | sampling_nd.powerlaw_nd |
| scifort_sampling_nd_bridge | sample_powerlognorm_nd |  |  | scifort_powerlognorm_rvs_nd_f64 |  | sampling_nd.powerlognorm_nd |
| scifort_sampling_nd_bridge | sample_powernorm_nd |  |  | scifort_powernorm_rvs_nd_f64 |  | sampling_nd.powernorm_nd |
| scifort_sampling_nd_bridge | sample_randint_nd |  |  | scifort_randint_rvs_nd_f64 |  | sampling_nd.randint_nd |
| scifort_sampling_nd_bridge | sample_rayleigh_nd |  |  | scifort_rayleigh_rvs_nd_f64 |  | sampling_nd.rayleigh_nd |
| scifort_sampling_nd_bridge | sample_rdist_nd |  |  | scifort_rdist_rvs_nd_f64 |  | sampling_nd.rdist_nd |
| scifort_sampling_nd_bridge | sample_recipinvgauss_nd |  |  | scifort_recipinvgauss_rvs_nd_f64 |  | sampling_nd.recipinvgauss_nd |
| scifort_sampling_nd_bridge | sample_rel_breitwigner_nd |  |  | scifort_rel_breitwigner_rvs_nd_f64 |  | sampling_nd.rel_breitwigner_nd |
| scifort_sampling_nd_bridge | sample_rice_nd |  |  | scifort_rice_rvs_nd_f64 |  | sampling_nd.rice_nd |
| scifort_sampling_nd_bridge | sample_semicircular_nd |  |  | scifort_semicircular_rvs_nd_f64 |  | sampling_nd.semicircular_nd |
| scifort_sampling_nd_bridge | sample_skellam_nd |  |  | scifort_skellam_rvs_nd_f64 |  | sampling_nd.skellam_nd |
| scifort_sampling_nd_bridge | sample_skewcauchy_nd |  |  | scifort_skewcauchy_rvs_nd_f64 |  | sampling_nd.skewcauchy_nd |
| scifort_sampling_nd_bridge | sample_skewnorm_nd |  |  | scifort_skewnorm_rvs_nd_f64 |  | sampling_nd.skewnorm_nd |
| scifort_sampling_nd_bridge | sample_studentized_range_nd |  |  | scifort_studentized_range_rvs_nd_f64 |  | sampling_nd.studentized_range_nd |
| scifort_sampling_nd_bridge | sample_t_nd |  |  | scifort_t_rvs_nd_f64 |  | sampling_nd.t_nd |
| scifort_sampling_nd_bridge | sample_trapezoid_nd |  |  | scifort_trapezoid_rvs_nd_f64 |  | sampling_nd.trapezoid_nd |
| scifort_sampling_nd_bridge | sample_triang_nd |  |  | scifort_triang_rvs_nd_f64 |  | sampling_nd.triang_nd |
| scifort_sampling_nd_bridge | sample_truncexpon_nd |  |  | scifort_truncexpon_rvs_nd_f64 |  | sampling_nd.truncexpon_nd |
| scifort_sampling_nd_bridge | sample_truncnorm_nd |  |  | scifort_truncnorm_rvs_nd_f64 |  | sampling_nd.truncnorm_nd |
| scifort_sampling_nd_bridge | sample_truncpareto_nd |  |  | scifort_truncpareto_rvs_nd_f64 |  | sampling_nd.truncpareto_nd |
| scifort_sampling_nd_bridge | sample_truncweibull_min_nd |  |  | scifort_truncweibull_min_rvs_nd_f64 |  | sampling_nd.truncweibull_min_nd |
| scifort_sampling_nd_bridge | sample_tukeylambda_nd |  |  | scifort_tukeylambda_rvs_nd_f64 |  | sampling_nd.tukeylambda_nd |
| scifort_sampling_nd_bridge | sample_uniform_nd |  |  | scifort_uniform_rvs_nd_f64 |  | sampling_nd.uniform_nd |
| scifort_sampling_nd_bridge | sample_vonmises_line_nd |  |  | scifort_vonmises_line_rvs_nd_f64 |  | sampling_nd.vonmises_line_nd |
| scifort_sampling_nd_bridge | sample_vonmises_nd |  |  | scifort_vonmises_rvs_nd_f64 |  | sampling_nd.vonmises_nd |
| scifort_sampling_nd_bridge | sample_wald_nd |  |  | scifort_wald_rvs_nd_f64 |  | sampling_nd.wald_nd |
| scifort_sampling_nd_bridge | sample_weibull_max_nd |  |  | scifort_weibull_max_rvs_nd_f64 |  | sampling_nd.weibull_max_nd |
| scifort_sampling_nd_bridge | sample_weibull_nd |  |  | scifort_weibull_rvs_nd_f64 |  | sampling_nd.weibull_nd |
| scifort_sampling_nd_bridge | sample_wrapcauchy_nd |  |  | scifort_wrapcauchy_rvs_nd_f64 |  | sampling_nd.wrapcauchy_nd |
| scifort_sampling_nd_bridge | sample_yulesimon_nd |  |  | scifort_yulesimon_rvs_nd_f64 |  | sampling_nd.yulesimon_nd |
| scifort_sampling_nd_bridge | sample_zipf_nd |  |  | scifort_zipf_rvs_nd_f64 |  | sampling_nd.zipf_nd |
| scifort_sampling_nd_bridge | sample_zipfian_nd |  |  | scifort_zipfian_rvs_nd_f64 |  | sampling_nd.zipfian_nd |
| scifort_schur_qz_bridge | reorder_complex |  |  | scifort_schur_factors_complex_reorder_complex_f64 |  | schur_factors_complex.reorder_complex |
| scifort_schur_qz_bridge | reorder_real |  |  | scifort_schur_factors_real_reorder_real_f64 |  | schur_factors_real.reorder_real |
| scifort_score_batch_bridge | gausshyper_logpdf_derivatives |  |  | scifort_gausshyper_logpdf_derivatives_batch_f64 |  | score_batch.gausshyper_logpdf_derivatives |
| scifort_score_batch_bridge | genhyperbolic_logpdf_derivatives |  |  | scifort_genhyperbolic_logpdf_derivatives_batch_f64 |  | score_batch.genhyperbolic_logpdf_derivatives |
| scifort_score_batch_bridge | geninvgauss_logpdf_derivatives |  |  | scifort_geninvgauss_logpdf_derivatives_batch_f64 |  | score_batch.geninvgauss_logpdf_derivatives |
| scifort_score_batch_bridge | irwinhall_logpdf_derivative |  |  | scifort_irwinhall_logpdf_derivative_batch_f64 |  | score_batch.irwinhall_logpdf_derivative |
| scifort_score_batch_bridge | ksone_logpdf_derivative |  |  | scifort_ksone_logpdf_derivative_batch_f64 |  | score_batch.ksone_logpdf_derivative |
| scifort_score_batch_bridge | kstwo_logpdf_derivative |  |  | scifort_kstwo_logpdf_derivative_batch_f64 |  | score_batch.kstwo_logpdf_derivative |
| scifort_score_batch_bridge | kstwobign_logpdf_derivative |  |  | scifort_kstwobign_logpdf_derivative_batch_f64 |  | score_batch.kstwobign_logpdf_derivative |
| scifort_score_batch_bridge | landau_logpdf_derivatives |  |  | scifort_landau_logpdf_derivatives_batch_f64 |  | score_batch.landau_logpdf_derivatives |
| scifort_score_batch_bridge | ncf_logpdf_derivatives |  |  | scifort_ncf_logpdf_derivatives_batch_f64 |  | score_batch.ncf_logpdf_derivatives |
| scifort_score_batch_bridge | nchypergeom_fisher_logpmf_derivative_odds |  |  | scifort_nchypergeom_fisher_logpmf_derivative_odds_batch_f64 |  | score_batch.nchypergeom_fisher_logpmf_derivative_odds |
| scifort_score_batch_bridge | nchypergeom_wallenius_logpmf_derivative_odds |  |  | scifort_nchypergeom_wallenius_logpmf_derivative_odds_batch_f64 |  | score_batch.nchypergeom_wallenius_logpmf_derivative_odds |
| scifort_score_batch_bridge | nct_logpdf_derivatives |  |  | scifort_nct_logpdf_derivatives_batch_f64 |  | score_batch.nct_logpdf_derivatives |
| scifort_score_batch_bridge | ncx2_logpdf_derivatives |  |  | scifort_ncx2_logpdf_derivatives_batch_f64 |  | score_batch.ncx2_logpdf_derivatives |
| scifort_score_batch_bridge | norminvgauss_logpdf_derivatives |  |  | scifort_norminvgauss_logpdf_derivatives_batch_f64 |  | score_batch.norminvgauss_logpdf_derivatives |
| scifort_score_batch_bridge | skellam_logpmf_derivatives |  |  | scifort_skellam_logpmf_derivatives_batch_f64 |  | score_batch.skellam_logpmf_derivatives |
| scifort_semicircular_probability_bridge | semicircular_cdf | scifort_semicircular_cdf_f64 | scifort_semicircular_cdf_vec_f64 |  | scifort_semicircular_cdf_elementwise_f64 | semicircular.cdf |
| scifort_semicircular_probability_bridge | semicircular_isf | scifort_semicircular_isf_f64 | scifort_semicircular_isf_vec_f64 |  | scifort_semicircular_isf_elementwise_f64 | semicircular.isf |
| scifort_semicircular_probability_bridge | semicircular_logcdf | scifort_semicircular_logcdf_f64 | scifort_semicircular_logcdf_vec_f64 |  | scifort_semicircular_logcdf_elementwise_f64 | semicircular.logcdf |
| scifort_semicircular_probability_bridge | semicircular_logpdf | scifort_semicircular_logpdf_f64 | scifort_semicircular_logpdf_vec_f64 |  | scifort_semicircular_logpdf_elementwise_f64 | semicircular.logpdf |
| scifort_semicircular_probability_bridge | semicircular_logsf | scifort_semicircular_logsf_f64 | scifort_semicircular_logsf_vec_f64 |  | scifort_semicircular_logsf_elementwise_f64 | semicircular.logsf |
| scifort_semicircular_probability_bridge | semicircular_pdf | scifort_semicircular_pdf_f64 | scifort_semicircular_pdf_vec_f64 |  | scifort_semicircular_pdf_elementwise_f64 | semicircular.pdf |
| scifort_semicircular_probability_bridge | semicircular_ppf | scifort_semicircular_ppf_f64 | scifort_semicircular_ppf_vec_f64 |  | scifort_semicircular_ppf_elementwise_f64 | semicircular.ppf |
| scifort_semicircular_probability_bridge | semicircular_sf | scifort_semicircular_sf_f64 | scifort_semicircular_sf_vec_f64 |  | scifort_semicircular_sf_elementwise_f64 | semicircular.sf |
| scifort_signal_abcd_normalize_bridge | abcd_normalize_complex |  |  | scifort_signal_abcd_normalize_abcd_normalize_complex |  | signal_abcd_normalize.abcd_normalize_complex |
| scifort_signal_abcd_normalize_bridge | abcd_normalize_integer |  |  | scifort_signal_abcd_normalize_abcd_normalize_integer |  | signal_abcd_normalize.abcd_normalize_integer |
| scifort_signal_abcd_normalize_bridge | abcd_normalize_real |  |  | scifort_signal_abcd_normalize_abcd_normalize_real |  | signal_abcd_normalize.abcd_normalize_real |
| scifort_signal_analog_bridge | findfreqs_complex |  |  | scifort_signal_analog_findfreqs_complex |  | signal_analog.findfreqs_complex |
| scifort_signal_analog_bridge | findfreqs_real |  |  | scifort_signal_analog_findfreqs_real |  | signal_analog.findfreqs_real |
| scifort_signal_analog_bridge | freqs_complex |  |  | scifort_signal_analog_freqs_complex |  | signal_analog.freqs_complex |
| scifort_signal_analog_bridge | freqs_real |  |  | scifort_signal_analog_freqs_real |  | signal_analog.freqs_real |
| scifort_signal_analog_bridge | freqs_zpk_complex_gain |  |  | scifort_signal_analog_freqs_zpk_complex_gain |  | signal_analog.freqs_zpk_complex_gain |
| scifort_signal_analog_bridge | freqs_zpk_real_gain |  |  | scifort_signal_analog_freqs_zpk_real_gain |  | signal_analog.freqs_zpk_real_gain |
| scifort_signal_analog_bridge | freqs_zpk_real_poles_complex_gain |  |  | scifort_signal_analog_freqs_zpk_real_poles_complex_gain |  | signal_analog.freqs_zpk_real_poles_complex_gain |
| scifort_signal_analog_bridge | freqs_zpk_real_poles_real_gain |  |  | scifort_signal_analog_freqs_zpk_real_poles_real_gain |  | signal_analog.freqs_zpk_real_poles_real_gain |
| scifort_signal_analog_bridge | freqs_zpk_real_roots |  |  | scifort_signal_analog_freqs_zpk_real_roots |  | signal_analog.freqs_zpk_real_roots |
| scifort_signal_analog_bridge | freqs_zpk_real_roots_complex_gain |  |  | scifort_signal_analog_freqs_zpk_real_roots_complex_gain |  | signal_analog.freqs_zpk_real_roots_complex_gain |
| scifort_signal_analog_bridge | freqs_zpk_real_zeros_complex_gain |  |  | scifort_signal_analog_freqs_zpk_real_zeros_complex_gain |  | signal_analog.freqs_zpk_real_zeros_complex_gain |
| scifort_signal_analog_bridge | freqs_zpk_real_zeros_real_gain |  |  | scifort_signal_analog_freqs_zpk_real_zeros_real_gain |  | signal_analog.freqs_zpk_real_zeros_real_gain |
| scifort_signal_analog_bridge | polynomial_roots |  |  | scifort_signal_analog_polynomial_roots |  | signal_analog.polynomial_roots |
| scifort_signal_analog_design_bridge | analog_iir |  |  | scifort_signal_analog_design_analog_iir |  | signal_analog_design.analog_iir |
| scifort_signal_analog_prototypes_bridge | besselap |  |  | scifort_signal_analog_prototypes_besselap |  | signal_analog_prototypes.besselap |
| scifort_signal_analog_prototypes_bridge | buttap |  |  | scifort_signal_analog_prototypes_buttap |  | signal_analog_prototypes.buttap |
| scifort_signal_analog_prototypes_bridge | cheb1ap |  |  | scifort_signal_analog_prototypes_cheb1ap |  | signal_analog_prototypes.cheb1ap |
| scifort_signal_analog_prototypes_bridge | cheb2ap |  |  | scifort_signal_analog_prototypes_cheb2ap |  | signal_analog_prototypes.cheb2ap |
| scifort_signal_analog_sos_bridge | iirfilter_sos_scalar |  |  | scifort_signal_analog_sos_iirfilter_sos_scalar |  | signal_analog_sos.iirfilter_sos_scalar |
| scifort_signal_analog_sos_bridge | iirfilter_sos_vector |  |  | scifort_signal_analog_sos_iirfilter_sos_vector |  | signal_analog_sos.iirfilter_sos_vector |
| scifort_signal_analog_sos_bridge | iirfilter_zpk_scalar |  |  | scifort_signal_analog_sos_iirfilter_zpk_scalar |  | signal_analog_sos.iirfilter_zpk_scalar |
| scifort_signal_analog_sos_bridge | iirfilter_zpk_vector |  |  | scifort_signal_analog_sos_iirfilter_zpk_vector |  | signal_analog_sos.iirfilter_zpk_vector |
| scifort_signal_analog_sos_bridge | sosfreqs |  |  | scifort_signal_analog_sos_sosfreqs |  | signal_analog_sos.sosfreqs |
| scifort_signal_analog_sos_bridge | zpk2sos_analog |  |  | scifort_signal_analog_sos_zpk2sos_analog |  | signal_analog_sos.zpk2sos_analog |
| scifort_signal_analytic_bridge | hilbert |  |  | scifort_signal_analytic_hilbert |  | signal_analytic.hilbert |
| scifort_signal_analytic_bridge | hilbert2_shape |  |  | scifort_signal_analytic_hilbert2_shape |  | signal_analytic.hilbert2_shape |
| scifort_signal_analytic_bridge | hilbert2_square |  |  | scifort_signal_analytic_hilbert2_square |  | signal_analytic.hilbert2_square |
| scifort_signal_analytic_nd_bridge | hilbert2_into |  |  | scifort_signal_analytic_nd_hilbert2_into |  | signal_analytic_nd.hilbert2_into |
| scifort_signal_analytic_nd_bridge | hilbert_into |  |  | scifort_signal_analytic_nd_hilbert_into |  | signal_analytic_nd.hilbert_into |
| scifort_signal_bessel_design_bridge | bessel_scalar |  |  | scifort_signal_bessel_design_bessel_scalar |  | signal_bessel_design.bessel_scalar |
| scifort_signal_bessel_design_bridge | bessel_vector |  |  | scifort_signal_bessel_design_bessel_vector |  | signal_bessel_design.bessel_vector |
| scifort_signal_bilinear_bridge | bilinear_complex |  |  | scifort_signal_bilinear_bilinear_complex |  | signal_bilinear.bilinear_complex |
| scifort_signal_bilinear_bridge | bilinear_real |  |  | scifort_signal_bilinear_bilinear_real |  | signal_bilinear.bilinear_real |
| scifort_signal_bilinear_bridge | bilinear_zpk_complex_gain |  |  | scifort_signal_bilinear_bilinear_zpk_complex_gain |  | signal_bilinear.bilinear_zpk_complex_gain |
| scifort_signal_bilinear_bridge | bilinear_zpk_real_gain |  |  | scifort_signal_bilinear_bilinear_zpk_real_gain |  | signal_bilinear.bilinear_zpk_real_gain |
| scifort_signal_clti_bridge | append |  |  | scifort_signal_clti_append |  | signal_clti.append |
| scifort_signal_clti_bridge | balanced_truncate |  |  | scifort_signal_clti_balanced_truncate |  | signal_clti.balanced_truncate |
| scifort_signal_clti_bridge | bode |  |  | scifort_signal_clti_bode |  | signal_clti.bode |
| scifort_signal_clti_bridge | bode_mimo |  |  | scifort_signal_clti_bode_mimo |  | signal_clti.bode_mimo |
| scifort_signal_clti_bridge | clti_ss_complex |  |  | scifort_signal_clti_clti_ss_complex |  | signal_clti.clti_ss_complex |
| scifort_signal_clti_bridge | clti_ss_real |  |  | scifort_signal_clti_clti_ss_real |  | signal_clti.clti_ss_real |
| scifort_signal_clti_bridge | clti_tf_complex |  |  | scifort_signal_clti_clti_tf_complex |  | signal_clti.clti_tf_complex |
| scifort_signal_clti_bridge | clti_tf_real |  |  | scifort_signal_clti_clti_tf_real |  | signal_clti.clti_tf_real |
| scifort_signal_clti_bridge | clti_zpk_complex |  |  | scifort_signal_clti_clti_zpk_complex |  | signal_clti.clti_zpk_complex |
| scifort_signal_clti_bridge | clti_zpk_complex_real_gain |  |  | scifort_signal_clti_clti_zpk_complex_real_gain |  | signal_clti.clti_zpk_complex_real_gain |
| scifort_signal_clti_bridge | clti_zpk_real |  |  | scifort_signal_clti_clti_zpk_real |  | signal_clti.clti_zpk_real |
| scifort_signal_clti_bridge | clti_zpk_real_complex_gain |  |  | scifort_signal_clti_clti_zpk_real_complex_gain |  | signal_clti.clti_zpk_real_complex_gain |
| scifort_signal_clti_bridge | controllability |  |  | scifort_signal_clti_controllability |  | signal_clti.controllability |
| scifort_signal_clti_bridge | feedback |  |  | scifort_signal_clti_feedback |  | signal_clti.feedback |
| scifort_signal_clti_bridge | freqresp |  |  | scifort_signal_clti_freqresp |  | signal_clti.freqresp |
| scifort_signal_clti_bridge | freqresp_mimo |  |  | scifort_signal_clti_freqresp_mimo |  | signal_clti.freqresp_mimo |
| scifort_signal_clti_bridge | get_status |  |  | scifort_signal_clti_get_status |  | signal_clti.get_status |
| scifort_signal_clti_bridge | gramians |  |  | scifort_signal_clti_gramians |  | signal_clti.gramians |
| scifort_signal_clti_bridge | impulse |  |  | scifort_signal_clti_impulse |  | signal_clti.impulse |
| scifort_signal_clti_bridge | minreal |  |  | scifort_signal_clti_minreal |  | signal_clti.minreal |
| scifort_signal_clti_bridge | ninputs |  |  | scifort_signal_clti_ninputs |  | signal_clti.ninputs |
| scifort_signal_clti_bridge | noutputs |  |  | scifort_signal_clti_noutputs |  | signal_clti.noutputs |
| scifort_signal_clti_bridge | nstates |  |  | scifort_signal_clti_nstates |  | signal_clti.nstates |
| scifort_signal_clti_bridge | observability |  |  | scifort_signal_clti_observability |  | signal_clti.observability |
| scifort_signal_clti_bridge | output_complex_matrix |  |  | scifort_signal_clti_output_complex_matrix |  | signal_clti.output_complex_matrix |
| scifort_signal_clti_bridge | output_complex_vector |  |  | scifort_signal_clti_output_complex_vector |  | signal_clti.output_complex_vector |
| scifort_signal_clti_bridge | output_real_matrix |  |  | scifort_signal_clti_output_real_matrix |  | signal_clti.output_real_matrix |
| scifort_signal_clti_bridge | output_real_vector |  |  | scifort_signal_clti_output_real_vector |  | signal_clti.output_real_vector |
| scifort_signal_clti_bridge | parallel |  |  | scifort_signal_clti_parallel |  | signal_clti.parallel |
| scifort_signal_clti_bridge | select_io |  |  | scifort_signal_clti_select_io |  | signal_clti.select_io |
| scifort_signal_clti_bridge | series |  |  | scifort_signal_clti_series |  | signal_clti.series |
| scifort_signal_clti_bridge | stable |  |  | scifort_signal_clti_stable |  | signal_clti.stable |
| scifort_signal_clti_bridge | step |  |  | scifort_signal_clti_step |  | signal_clti.step |
| scifort_signal_clti_bridge | to_discrete |  |  | scifort_signal_clti_to_discrete |  | signal_clti.to_discrete |
| scifort_signal_clti_bridge | to_ss |  |  | scifort_signal_clti_to_ss |  | signal_clti.to_ss |
| scifort_signal_clti_bridge | to_tf |  |  | scifort_signal_clti_to_tf |  | signal_clti.to_tf |
| scifort_signal_clti_bridge | to_zpk |  |  | scifort_signal_clti_to_zpk |  | signal_clti.to_zpk |
| scifort_signal_cont2discrete_bridge | cont2discrete_ss_complex |  |  | scifort_signal_cont2discrete_ss_complex |  | signal_cont2discrete.cont2discrete_ss_complex |
| scifort_signal_cont2discrete_bridge | cont2discrete_ss_real |  |  | scifort_signal_cont2discrete_ss_real |  | signal_cont2discrete.cont2discrete_ss_real |
| scifort_signal_cont2discrete_bridge | cont2discrete_tf_complex |  |  | scifort_signal_cont2discrete_tf_complex |  | signal_cont2discrete.cont2discrete_tf_complex |
| scifort_signal_cont2discrete_bridge | cont2discrete_tf_complex_multi |  |  | scifort_signal_cont2discrete_tf_complex_multi |  | signal_cont2discrete.cont2discrete_tf_complex_multi |
| scifort_signal_cont2discrete_bridge | cont2discrete_tf_real |  |  | scifort_signal_cont2discrete_tf_real |  | signal_cont2discrete.cont2discrete_tf_real |
| scifort_signal_cont2discrete_bridge | cont2discrete_tf_real_multi |  |  | scifort_signal_cont2discrete_tf_real_multi |  | signal_cont2discrete.cont2discrete_tf_real_multi |
| scifort_signal_cont2discrete_bridge | cont2discrete_zpk_complex |  |  | scifort_signal_cont2discrete_zpk_complex |  | signal_cont2discrete.cont2discrete_zpk_complex |
| scifort_signal_cont2discrete_bridge | cont2discrete_zpk_complex_real_gain |  |  | scifort_signal_cont2discrete_zpk_complex_real_gain |  | signal_cont2discrete.cont2discrete_zpk_complex_real_gain |
| scifort_signal_cont2discrete_bridge | cont2discrete_zpk_real |  |  | scifort_signal_cont2discrete_zpk_real |  | signal_cont2discrete.cont2discrete_zpk_real |
| scifort_signal_cont2discrete_bridge | cont2discrete_zpk_real_complex_gain |  |  | scifort_signal_cont2discrete_zpk_real_complex_gain |  | signal_cont2discrete.cont2discrete_zpk_real_complex_gain |
| scifort_signal_convolution2d_bridge | convolve2d_complex |  |  | scifort_signal_convolution2d_convolve2d_complex |  | signal_convolution2d.convolve2d_complex |
| scifort_signal_convolution2d_bridge | convolve2d_complex_real |  |  | scifort_signal_convolution2d_convolve2d_complex_real |  | signal_convolution2d.convolve2d_complex_real |
| scifort_signal_convolution2d_bridge | convolve2d_real |  |  | scifort_signal_convolution2d_convolve2d_real |  | signal_convolution2d.convolve2d_real |
| scifort_signal_convolution2d_bridge | convolve2d_real_complex |  |  | scifort_signal_convolution2d_convolve2d_real_complex |  | signal_convolution2d.convolve2d_real_complex |
| scifort_signal_convolution2d_bridge | correlate2d_complex |  |  | scifort_signal_convolution2d_correlate2d_complex |  | signal_convolution2d.correlate2d_complex |
| scifort_signal_convolution2d_bridge | correlate2d_complex_real |  |  | scifort_signal_convolution2d_correlate2d_complex_real |  | signal_convolution2d.correlate2d_complex_real |
| scifort_signal_convolution2d_bridge | correlate2d_real |  |  | scifort_signal_convolution2d_correlate2d_real |  | signal_convolution2d.correlate2d_real |
| scifort_signal_convolution2d_bridge | correlate2d_real_complex |  |  | scifort_signal_convolution2d_correlate2d_real_complex |  | signal_convolution2d.correlate2d_real_complex |
| scifort_signal_convolution_bridge | choose_conv_method_complex |  |  | scifort_signal_convolution_choose_conv_method_complex |  | signal_convolution.choose_conv_method_complex |
| scifort_signal_convolution_bridge | choose_conv_method_complex_real |  |  | scifort_signal_convolution_choose_conv_method_complex_real |  | signal_convolution.choose_conv_method_complex_real |
| scifort_signal_convolution_bridge | choose_conv_method_real |  |  | scifort_signal_convolution_choose_conv_method_real |  | signal_convolution.choose_conv_method_real |
| scifort_signal_convolution_bridge | choose_conv_method_real_complex |  |  | scifort_signal_convolution_choose_conv_method_real_complex |  | signal_convolution.choose_conv_method_real_complex |
| scifort_signal_convolution_bridge | convolve_complex |  |  | scifort_signal_convolution_convolve_complex |  | signal_convolution.convolve_complex |
| scifort_signal_convolution_bridge | convolve_complex_real |  |  | scifort_signal_convolution_convolve_complex_real |  | signal_convolution.convolve_complex_real |
| scifort_signal_convolution_bridge | convolve_real |  |  | scifort_signal_convolution_convolve_real |  | signal_convolution.convolve_real |
| scifort_signal_convolution_bridge | convolve_real_complex |  |  | scifort_signal_convolution_convolve_real_complex |  | signal_convolution.convolve_real_complex |
| scifort_signal_convolution_bridge | correlate_complex |  |  | scifort_signal_convolution_correlate_complex |  | signal_convolution.correlate_complex |
| scifort_signal_convolution_bridge | correlate_complex_real |  |  | scifort_signal_convolution_correlate_complex_real |  | signal_convolution.correlate_complex_real |
| scifort_signal_convolution_bridge | correlate_real |  |  | scifort_signal_convolution_correlate_real |  | signal_convolution.correlate_real |
| scifort_signal_convolution_bridge | correlate_real_complex |  |  | scifort_signal_convolution_correlate_real_complex |  | signal_convolution.correlate_real_complex |
| scifort_signal_convolution_bridge | correlation_lags |  |  | scifort_signal_convolution_correlation_lags |  | signal_convolution.correlation_lags |
| scifort_signal_convolution_nd_bridge | convolution_shape_nd |  |  | scifort_signal_convolution_nd_convolution_shape_nd |  | signal_convolution_nd.convolution_shape_nd |
| scifort_signal_convolution_nd_bridge | convolve_nd_cc |  |  | scifort_signal_convolution_nd_convolve_nd_cc |  | signal_convolution_nd.convolve_nd_cc |
| scifort_signal_convolution_nd_bridge | convolve_nd_cr |  |  | scifort_signal_convolution_nd_convolve_nd_cr |  | signal_convolution_nd.convolve_nd_cr |
| scifort_signal_convolution_nd_bridge | convolve_nd_rc |  |  | scifort_signal_convolution_nd_convolve_nd_rc |  | signal_convolution_nd.convolve_nd_rc |
| scifort_signal_convolution_nd_bridge | convolve_nd_rr |  |  | scifort_signal_convolution_nd_convolve_nd_rr |  | signal_convolution_nd.convolve_nd_rr |
| scifort_signal_convolution_nd_bridge | correlate_nd_cc |  |  | scifort_signal_convolution_nd_correlate_nd_cc |  | signal_convolution_nd.correlate_nd_cc |
| scifort_signal_convolution_nd_bridge | correlate_nd_cr |  |  | scifort_signal_convolution_nd_correlate_nd_cr |  | signal_convolution_nd.correlate_nd_cr |
| scifort_signal_convolution_nd_bridge | correlate_nd_rc |  |  | scifort_signal_convolution_nd_correlate_nd_rc |  | signal_convolution_nd.correlate_nd_rc |
| scifort_signal_convolution_nd_bridge | correlate_nd_rr |  |  | scifort_signal_convolution_nd_correlate_nd_rr |  | signal_convolution_nd.correlate_nd_rr |
| scifort_signal_cwt_peaks_bridge | cwt_complex_wavelet_complex |  |  | scifort_signal_cwt_peaks_cwt_complex_wavelet_complex |  | signal_cwt_peaks.cwt_complex_wavelet_complex |
| scifort_signal_cwt_peaks_bridge | cwt_complex_wavelet_real |  |  | scifort_signal_cwt_peaks_cwt_complex_wavelet_real |  | signal_cwt_peaks.cwt_complex_wavelet_real |
| scifort_signal_cwt_peaks_bridge | cwt_morlet2_complex |  |  | scifort_signal_cwt_peaks_cwt_morlet2_complex |  | signal_cwt_peaks.cwt_morlet2_complex |
| scifort_signal_cwt_peaks_bridge | cwt_morlet2_real |  |  | scifort_signal_cwt_peaks_cwt_morlet2_real |  | signal_cwt_peaks.cwt_morlet2_real |
| scifort_signal_cwt_peaks_bridge | cwt_ricker |  |  | scifort_signal_cwt_peaks_cwt_ricker |  | signal_cwt_peaks.cwt_ricker |
| scifort_signal_cwt_peaks_bridge | cwt_wavelet |  |  | scifort_signal_cwt_peaks_cwt_wavelet |  | signal_cwt_peaks.cwt_wavelet |
| scifort_signal_cwt_peaks_bridge | find_peaks_cwt |  |  | scifort_signal_cwt_peaks_find_peaks_cwt |  | signal_cwt_peaks.find_peaks_cwt |
| scifort_signal_cwt_peaks_bridge | find_peaks_cwt_complex_complex |  |  | scifort_signal_cwt_peaks_find_peaks_cwt_complex_complex |  | signal_cwt_peaks.find_peaks_cwt_complex_complex |
| scifort_signal_cwt_peaks_bridge | find_peaks_cwt_complex_real |  |  | scifort_signal_cwt_peaks_find_peaks_cwt_complex_real |  | signal_cwt_peaks.find_peaks_cwt_complex_real |
| scifort_signal_cwt_peaks_bridge | find_peaks_cwt_magnitude |  |  | scifort_signal_cwt_peaks_find_peaks_cwt_magnitude |  | signal_cwt_peaks.find_peaks_cwt_magnitude |
| scifort_signal_cwt_peaks_bridge | morlet2_wavelet |  |  | scifort_signal_cwt_peaks_morlet2_wavelet |  | signal_cwt_peaks.morlet2_wavelet |
| scifort_signal_cwt_peaks_bridge | ricker_wavelet |  |  | scifort_signal_cwt_peaks_ricker_wavelet |  | signal_cwt_peaks.ricker_wavelet |
| scifort_signal_czt_bridge | czt_complex |  |  | scifort_signal_czt_czt_complex |  | signal_czt.czt_complex |
| scifort_signal_czt_bridge | czt_plan_initialize |  |  | scifort_signal_czt_czt_plan_initialize |  | signal_czt.czt_plan_initialize |
| scifort_signal_czt_bridge | czt_plan_input_length |  |  | scifort_signal_czt_czt_plan_input_length |  | signal_czt.czt_plan_input_length |
| scifort_signal_czt_bridge | czt_plan_is_valid |  |  | scifort_signal_czt_czt_plan_is_valid |  | signal_czt.czt_plan_is_valid |
| scifort_signal_czt_bridge | czt_plan_output_length |  |  | scifort_signal_czt_czt_plan_output_length |  | signal_czt.czt_plan_output_length |
| scifort_signal_czt_bridge | czt_plan_points |  |  | scifort_signal_czt_czt_plan_points |  | signal_czt.czt_plan_points |
| scifort_signal_czt_bridge | czt_plan_transform_complex |  |  | scifort_signal_czt_czt_plan_transform_complex |  | signal_czt.czt_plan_transform_complex |
| scifort_signal_czt_bridge | czt_plan_transform_complex_2d |  |  | scifort_signal_czt_czt_plan_transform_complex_2d |  | signal_czt.czt_plan_transform_complex_2d |
| scifort_signal_czt_bridge | czt_plan_transform_real |  |  | scifort_signal_czt_czt_plan_transform_real |  | signal_czt.czt_plan_transform_real |
| scifort_signal_czt_bridge | czt_plan_transform_real_2d |  |  | scifort_signal_czt_czt_plan_transform_real_2d |  | signal_czt.czt_plan_transform_real_2d |
| scifort_signal_czt_bridge | czt_points |  |  | scifort_signal_czt_czt_points |  | signal_czt.czt_points |
| scifort_signal_czt_bridge | czt_real |  |  | scifort_signal_czt_czt_real |  | signal_czt.czt_real |
| scifort_signal_czt_bridge | zoom_fft_complex |  |  | scifort_signal_czt_zoom_fft_complex |  | signal_czt.zoom_fft_complex |
| scifort_signal_czt_bridge | zoom_fft_complex_scalar |  |  | scifort_signal_czt_zoom_fft_complex_scalar |  | signal_czt.zoom_fft_complex_scalar |
| scifort_signal_czt_bridge | zoom_fft_real |  |  | scifort_signal_czt_zoom_fft_real |  | signal_czt.zoom_fft_real |
| scifort_signal_czt_bridge | zoom_fft_real_scalar |  |  | scifort_signal_czt_zoom_fft_real_scalar |  | signal_czt.zoom_fft_real_scalar |
| scifort_signal_czt_bridge | zoom_plan_frequencies |  |  | scifort_signal_czt_zoom_plan_frequencies |  | signal_czt.zoom_plan_frequencies |
| scifort_signal_czt_bridge | zoom_plan_initialize_pair |  |  | scifort_signal_czt_zoom_plan_initialize_pair |  | signal_czt.zoom_plan_initialize_pair |
| scifort_signal_czt_bridge | zoom_plan_initialize_scalar |  |  | scifort_signal_czt_zoom_plan_initialize_scalar |  | signal_czt.zoom_plan_initialize_scalar |
| scifort_signal_czt_bridge | zoom_plan_input_length |  |  | scifort_signal_czt_zoom_plan_input_length |  | signal_czt.zoom_plan_input_length |
| scifort_signal_czt_bridge | zoom_plan_is_valid |  |  | scifort_signal_czt_zoom_plan_is_valid |  | signal_czt.zoom_plan_is_valid |
| scifort_signal_czt_bridge | zoom_plan_output_length |  |  | scifort_signal_czt_zoom_plan_output_length |  | signal_czt.zoom_plan_output_length |
| scifort_signal_czt_bridge | zoom_plan_transform_complex |  |  | scifort_signal_czt_zoom_plan_transform_complex |  | signal_czt.zoom_plan_transform_complex |
| scifort_signal_czt_bridge | zoom_plan_transform_complex_2d |  |  | scifort_signal_czt_zoom_plan_transform_complex_2d |  | signal_czt.zoom_plan_transform_complex_2d |
| scifort_signal_czt_bridge | zoom_plan_transform_real |  |  | scifort_signal_czt_zoom_plan_transform_real |  | signal_czt.zoom_plan_transform_real |
| scifort_signal_czt_bridge | zoom_plan_transform_real_2d |  |  | scifort_signal_czt_zoom_plan_transform_real_2d |  | signal_czt.zoom_plan_transform_real_2d |
| scifort_signal_czt_nd_bridge | czt_into_complex |  |  | scifort_signal_czt_nd_czt_into_complex |  | signal_czt_nd.czt_into_complex |
| scifort_signal_czt_nd_bridge | czt_into_real |  |  | scifort_signal_czt_nd_czt_into_real |  | signal_czt_nd.czt_into_real |
| scifort_signal_czt_nd_bridge | czt_plan_into_complex |  |  | scifort_signal_czt_nd_czt_plan_into_complex |  | signal_czt_nd.czt_plan_into_complex |
| scifort_signal_czt_nd_bridge | czt_plan_into_real |  |  | scifort_signal_czt_nd_czt_plan_into_real |  | signal_czt_nd.czt_plan_into_real |
| scifort_signal_czt_nd_bridge | zoom_into_complex_pair |  |  | scifort_signal_czt_nd_zoom_into_complex_pair |  | signal_czt_nd.zoom_into_complex_pair |
| scifort_signal_czt_nd_bridge | zoom_into_complex_scalar |  |  | scifort_signal_czt_nd_zoom_into_complex_scalar |  | signal_czt_nd.zoom_into_complex_scalar |
| scifort_signal_czt_nd_bridge | zoom_into_real_pair |  |  | scifort_signal_czt_nd_zoom_into_real_pair |  | signal_czt_nd.zoom_into_real_pair |
| scifort_signal_czt_nd_bridge | zoom_into_real_scalar |  |  | scifort_signal_czt_nd_zoom_into_real_scalar |  | signal_czt_nd.zoom_into_real_scalar |
| scifort_signal_czt_nd_bridge | zoom_plan_into_complex |  |  | scifort_signal_czt_nd_zoom_plan_into_complex |  | signal_czt_nd.zoom_plan_into_complex |
| scifort_signal_czt_nd_bridge | zoom_plan_into_real |  |  | scifort_signal_czt_nd_zoom_plan_into_real |  | signal_czt_nd.zoom_plan_into_real |
| scifort_signal_design_bridge | butter_scalar |  |  | scifort_signal_design_butter_scalar |  | signal_design.butter_scalar |
| scifort_signal_design_bridge | butter_vector |  |  | scifort_signal_design_butter_vector |  | signal_design.butter_vector |
| scifort_signal_design_bridge | cheby1_scalar |  |  | scifort_signal_design_cheby1_scalar |  | signal_design.cheby1_scalar |
| scifort_signal_design_bridge | cheby1_vector |  |  | scifort_signal_design_cheby1_vector |  | signal_design.cheby1_vector |
| scifort_signal_design_bridge | firwin_scalar |  |  | scifort_signal_design_firwin_scalar |  | signal_design.firwin_scalar |
| scifort_signal_design_bridge | firwin_scalar_logical |  |  | scifort_signal_design_firwin_scalar_logical |  | signal_design.firwin_scalar_logical |
| scifort_signal_design_bridge | firwin_vector |  |  | scifort_signal_design_firwin_vector |  | signal_design.firwin_vector |
| scifort_signal_design_bridge | firwin_vector_logical |  |  | scifort_signal_design_firwin_vector_logical |  | signal_design.firwin_vector_logical |
| scifort_signal_design_bridge | freqz_complex |  |  | scifort_signal_design_freqz_complex |  | signal_design.freqz_complex |
| scifort_signal_design_bridge | freqz_real |  |  | scifort_signal_design_freqz_real |  | signal_design.freqz_real |
| scifort_signal_design_bridge | freqz_zpk_complex_gain |  |  | scifort_signal_design_freqz_zpk_complex_gain |  | signal_design.freqz_zpk_complex_gain |
| scifort_signal_design_bridge | freqz_zpk_real_gain |  |  | scifort_signal_design_freqz_zpk_real_gain |  | signal_design.freqz_zpk_real_gain |
| scifort_signal_design_bridge | freqz_zpk_real_poles_complex_gain |  |  | scifort_signal_design_freqz_zpk_real_poles_complex_gain |  | signal_design.freqz_zpk_real_poles_complex_gain |
| scifort_signal_design_bridge | freqz_zpk_real_poles_real_gain |  |  | scifort_signal_design_freqz_zpk_real_poles_real_gain |  | signal_design.freqz_zpk_real_poles_real_gain |
| scifort_signal_design_bridge | freqz_zpk_real_roots |  |  | scifort_signal_design_freqz_zpk_real_roots |  | signal_design.freqz_zpk_real_roots |
| scifort_signal_design_bridge | freqz_zpk_real_roots_complex_gain |  |  | scifort_signal_design_freqz_zpk_real_roots_complex_gain |  | signal_design.freqz_zpk_real_roots_complex_gain |
| scifort_signal_design_bridge | freqz_zpk_real_zeros_complex_gain |  |  | scifort_signal_design_freqz_zpk_real_zeros_complex_gain |  | signal_design.freqz_zpk_real_zeros_complex_gain |
| scifort_signal_design_bridge | freqz_zpk_real_zeros_real_gain |  |  | scifort_signal_design_freqz_zpk_real_zeros_real_gain |  | signal_design.freqz_zpk_real_zeros_real_gain |
| scifort_signal_design_bridge | group_delay_complex |  |  | scifort_signal_design_group_delay_complex |  | signal_design.group_delay_complex |
| scifort_signal_design_bridge | group_delay_real |  |  | scifort_signal_design_group_delay_real |  | signal_design.group_delay_real |
| scifort_signal_design_bridge | group_delay_sos_complex |  |  | scifort_signal_design_group_delay_sos_complex |  | signal_design.group_delay_sos_complex |
| scifort_signal_design_bridge | group_delay_sos_real |  |  | scifort_signal_design_group_delay_sos_real |  | signal_design.group_delay_sos_real |
| scifort_signal_design_bridge | group_delay_zpk_complex_gain |  |  | scifort_signal_design_group_delay_zpk_complex_gain |  | signal_design.group_delay_zpk_complex_gain |
| scifort_signal_design_bridge | group_delay_zpk_real_gain |  |  | scifort_signal_design_group_delay_zpk_real_gain |  | signal_design.group_delay_zpk_real_gain |
| scifort_signal_design_bridge | group_delay_zpk_real_poles_complex_gain |  |  | scifort_signal_design_group_delay_zpk_real_poles_complex_gain |  | signal_design.group_delay_zpk_real_poles_complex_gain |
| scifort_signal_design_bridge | group_delay_zpk_real_poles_real_gain |  |  | scifort_signal_design_group_delay_zpk_real_poles_real_gain |  | signal_design.group_delay_zpk_real_poles_real_gain |
| scifort_signal_design_bridge | group_delay_zpk_real_roots |  |  | scifort_signal_design_group_delay_zpk_real_roots |  | signal_design.group_delay_zpk_real_roots |
| scifort_signal_design_bridge | group_delay_zpk_real_roots_complex_gain |  |  | scifort_signal_design_group_delay_zpk_real_roots_complex_gain |  | signal_design.group_delay_zpk_real_roots_complex_gain |
| scifort_signal_design_bridge | group_delay_zpk_real_zeros_complex_gain |  |  | scifort_signal_design_group_delay_zpk_real_zeros_complex_gain |  | signal_design.group_delay_zpk_real_zeros_complex_gain |
| scifort_signal_design_bridge | group_delay_zpk_real_zeros_real_gain |  |  | scifort_signal_design_group_delay_zpk_real_zeros_real_gain |  | signal_design.group_delay_zpk_real_zeros_real_gain |
| scifort_signal_design_bridge | kaiser_atten |  |  | scifort_signal_design_kaiser_atten |  | signal_design.kaiser_atten |
| scifort_signal_design_bridge | kaiser_beta |  |  | scifort_signal_design_kaiser_beta |  | signal_design.kaiser_beta |
| scifort_signal_design_bridge | kaiserord |  |  | scifort_signal_design_kaiserord |  | signal_design.kaiserord |
| scifort_signal_design_bridge | sos2tf |  |  | scifort_signal_design_sos2tf |  | signal_design.sos2tf |
| scifort_signal_design_bridge | sosfreqz_complex |  |  | scifort_signal_design_sosfreqz_complex |  | signal_design.sosfreqz_complex |
| scifort_signal_design_bridge | sosfreqz_real |  |  | scifort_signal_design_sosfreqz_real |  | signal_design.sosfreqz_real |
| scifort_signal_detrending_bridge | detrend_complex_1d |  |  | scifort_signal_detrending_detrend_complex_1d |  | signal_detrending.detrend_complex_1d |
| scifort_signal_detrending_bridge | detrend_complex_2d |  |  | scifort_signal_detrending_detrend_complex_2d |  | signal_detrending.detrend_complex_2d |
| scifort_signal_detrending_bridge | detrend_complex_3d |  |  | scifort_signal_detrending_detrend_complex_3d |  | signal_detrending.detrend_complex_3d |
| scifort_signal_detrending_bridge | detrend_real_1d |  |  | scifort_signal_detrending_detrend_real_1d |  | signal_detrending.detrend_real_1d |
| scifort_signal_detrending_bridge | detrend_real_2d |  |  | scifort_signal_detrending_detrend_real_2d |  | signal_detrending.detrend_real_2d |
| scifort_signal_detrending_bridge | detrend_real_3d |  |  | scifort_signal_detrending_detrend_real_3d |  | signal_detrending.detrend_real_3d |
| scifort_signal_dlsim_bridge | dimpulse_sos_complex |  |  | scifort_signal_dlsim_dimpulse_sos_complex |  | signal_dlsim.dimpulse_sos_complex |
| scifort_signal_dlsim_bridge | dimpulse_sos_real |  |  | scifort_signal_dlsim_dimpulse_sos_real |  | signal_dlsim.dimpulse_sos_real |
| scifort_signal_dlsim_bridge | dimpulse_ss_complex |  |  | scifort_signal_dlsim_dimpulse_ss_complex |  | signal_dlsim.dimpulse_ss_complex |
| scifort_signal_dlsim_bridge | dimpulse_ss_real |  |  | scifort_signal_dlsim_dimpulse_ss_real |  | signal_dlsim.dimpulse_ss_real |
| scifort_signal_dlsim_bridge | dimpulse_tf_complex |  |  | scifort_signal_dlsim_dimpulse_tf_complex |  | signal_dlsim.dimpulse_tf_complex |
| scifort_signal_dlsim_bridge | dimpulse_tf_real |  |  | scifort_signal_dlsim_dimpulse_tf_real |  | signal_dlsim.dimpulse_tf_real |
| scifort_signal_dlsim_bridge | dimpulse_zpk_complex |  |  | scifort_signal_dlsim_dimpulse_zpk_complex |  | signal_dlsim.dimpulse_zpk_complex |
| scifort_signal_dlsim_bridge | dimpulse_zpk_real |  |  | scifort_signal_dlsim_dimpulse_zpk_real |  | signal_dlsim.dimpulse_zpk_real |
| scifort_signal_dlsim_bridge | dlsim_sos_bank_independent_cc |  |  | scifort_signal_dlsim_dlsim_sos_bank_independent_cc |  | signal_dlsim.dlsim_sos_bank_independent_cc |
| scifort_signal_dlsim_bridge | dlsim_sos_bank_independent_cr |  |  | scifort_signal_dlsim_dlsim_sos_bank_independent_cr |  | signal_dlsim.dlsim_sos_bank_independent_cr |
| scifort_signal_dlsim_bridge | dlsim_sos_bank_independent_rc |  |  | scifort_signal_dlsim_dlsim_sos_bank_independent_rc |  | signal_dlsim.dlsim_sos_bank_independent_rc |
| scifort_signal_dlsim_bridge | dlsim_sos_bank_independent_rr |  |  | scifort_signal_dlsim_dlsim_sos_bank_independent_rr |  | signal_dlsim.dlsim_sos_bank_independent_rr |
| scifort_signal_dlsim_bridge | dlsim_sos_bank_shared_cc |  |  | scifort_signal_dlsim_dlsim_sos_bank_shared_cc |  | signal_dlsim.dlsim_sos_bank_shared_cc |
| scifort_signal_dlsim_bridge | dlsim_sos_bank_shared_cr |  |  | scifort_signal_dlsim_dlsim_sos_bank_shared_cr |  | signal_dlsim.dlsim_sos_bank_shared_cr |
| scifort_signal_dlsim_bridge | dlsim_sos_bank_shared_rc |  |  | scifort_signal_dlsim_dlsim_sos_bank_shared_rc |  | signal_dlsim.dlsim_sos_bank_shared_rc |
| scifort_signal_dlsim_bridge | dlsim_sos_bank_shared_rr |  |  | scifort_signal_dlsim_dlsim_sos_bank_shared_rr |  | signal_dlsim.dlsim_sos_bank_shared_rr |
| scifort_signal_dlsim_bridge | dlsim_sos_complex |  |  | scifort_signal_dlsim_dlsim_sos_complex |  | signal_dlsim.dlsim_sos_complex |
| scifort_signal_dlsim_bridge | dlsim_sos_complex_real_input |  |  | scifort_signal_dlsim_dlsim_sos_complex_real_input |  | signal_dlsim.dlsim_sos_complex_real_input |
| scifort_signal_dlsim_bridge | dlsim_sos_real |  |  | scifort_signal_dlsim_dlsim_sos_real |  | signal_dlsim.dlsim_sos_real |
| scifort_signal_dlsim_bridge | dlsim_sos_real_complex_input |  |  | scifort_signal_dlsim_dlsim_sos_real_complex_input |  | signal_dlsim.dlsim_sos_real_complex_input |
| scifort_signal_dlsim_bridge | dlsim_ss_complex |  |  | scifort_signal_dlsim_dlsim_ss_complex |  | signal_dlsim.dlsim_ss_complex |
| scifort_signal_dlsim_bridge | dlsim_ss_complex_real_input |  |  | scifort_signal_dlsim_dlsim_ss_complex_real_input |  | signal_dlsim.dlsim_ss_complex_real_input |
| scifort_signal_dlsim_bridge | dlsim_ss_real |  |  | scifort_signal_dlsim_dlsim_ss_real |  | signal_dlsim.dlsim_ss_real |
| scifort_signal_dlsim_bridge | dlsim_ss_real_complex_input |  |  | scifort_signal_dlsim_dlsim_ss_real_complex_input |  | signal_dlsim.dlsim_ss_real_complex_input |
| scifort_signal_dlsim_bridge | dlsim_tf_complex |  |  | scifort_signal_dlsim_dlsim_tf_complex |  | signal_dlsim.dlsim_tf_complex |
| scifort_signal_dlsim_bridge | dlsim_tf_complex_real_input |  |  | scifort_signal_dlsim_dlsim_tf_complex_real_input |  | signal_dlsim.dlsim_tf_complex_real_input |
| scifort_signal_dlsim_bridge | dlsim_tf_real |  |  | scifort_signal_dlsim_dlsim_tf_real |  | signal_dlsim.dlsim_tf_real |
| scifort_signal_dlsim_bridge | dlsim_tf_real_complex_input |  |  | scifort_signal_dlsim_dlsim_tf_real_complex_input |  | signal_dlsim.dlsim_tf_real_complex_input |
| scifort_signal_dlsim_bridge | dlsim_zpk_complex |  |  | scifort_signal_dlsim_dlsim_zpk_complex |  | signal_dlsim.dlsim_zpk_complex |
| scifort_signal_dlsim_bridge | dlsim_zpk_real |  |  | scifort_signal_dlsim_dlsim_zpk_real |  | signal_dlsim.dlsim_zpk_real |
| scifort_signal_dlsim_bridge | dstep_sos_complex |  |  | scifort_signal_dlsim_dstep_sos_complex |  | signal_dlsim.dstep_sos_complex |
| scifort_signal_dlsim_bridge | dstep_sos_real |  |  | scifort_signal_dlsim_dstep_sos_real |  | signal_dlsim.dstep_sos_real |
| scifort_signal_dlsim_bridge | dstep_ss_complex |  |  | scifort_signal_dlsim_dstep_ss_complex |  | signal_dlsim.dstep_ss_complex |
| scifort_signal_dlsim_bridge | dstep_ss_real |  |  | scifort_signal_dlsim_dstep_ss_real |  | signal_dlsim.dstep_ss_real |
| scifort_signal_dlsim_bridge | dstep_tf_complex |  |  | scifort_signal_dlsim_dstep_tf_complex |  | signal_dlsim.dstep_tf_complex |
| scifort_signal_dlsim_bridge | dstep_tf_real |  |  | scifort_signal_dlsim_dstep_tf_real |  | signal_dlsim.dstep_tf_real |
| scifort_signal_dlsim_bridge | dstep_zpk_complex |  |  | scifort_signal_dlsim_dstep_zpk_complex |  | signal_dlsim.dstep_zpk_complex |
| scifort_signal_dlsim_bridge | dstep_zpk_real |  |  | scifort_signal_dlsim_dstep_zpk_real |  | signal_dlsim.dstep_zpk_real |
| scifort_signal_dlti_bridge | append |  |  | scifort_signal_dlti_append |  | signal_dlti.append |
| scifort_signal_dlti_bridge | balanced_truncate |  |  | scifort_signal_dlti_balanced_truncate |  | signal_dlti.balanced_truncate |
| scifort_signal_dlti_bridge | bode |  |  | scifort_signal_dlti_bode |  | signal_dlti.bode |
| scifort_signal_dlti_bridge | bode_mimo |  |  | scifort_signal_dlti_bode_mimo |  | signal_dlti.bode_mimo |
| scifort_signal_dlti_bridge | controllability |  |  | scifort_signal_dlti_controllability |  | signal_dlti.controllability |
| scifort_signal_dlti_bridge | dlti_ss_complex |  |  | scifort_signal_dlti_dlti_ss_complex |  | signal_dlti.dlti_ss_complex |
| scifort_signal_dlti_bridge | dlti_ss_real |  |  | scifort_signal_dlti_dlti_ss_real |  | signal_dlti.dlti_ss_real |
| scifort_signal_dlti_bridge | dlti_tf_complex |  |  | scifort_signal_dlti_dlti_tf_complex |  | signal_dlti.dlti_tf_complex |
| scifort_signal_dlti_bridge | dlti_tf_real |  |  | scifort_signal_dlti_dlti_tf_real |  | signal_dlti.dlti_tf_real |
| scifort_signal_dlti_bridge | dlti_zpk_complex |  |  | scifort_signal_dlti_dlti_zpk_complex |  | signal_dlti.dlti_zpk_complex |
| scifort_signal_dlti_bridge | dlti_zpk_complex_real_gain |  |  | scifort_signal_dlti_dlti_zpk_complex_real_gain |  | signal_dlti.dlti_zpk_complex_real_gain |
| scifort_signal_dlti_bridge | dlti_zpk_real |  |  | scifort_signal_dlti_dlti_zpk_real |  | signal_dlti.dlti_zpk_real |
| scifort_signal_dlti_bridge | dlti_zpk_real_complex_gain |  |  | scifort_signal_dlti_dlti_zpk_real_complex_gain |  | signal_dlti.dlti_zpk_real_complex_gain |
| scifort_signal_dlti_bridge | feedback |  |  | scifort_signal_dlti_feedback |  | signal_dlti.feedback |
| scifort_signal_dlti_bridge | freqresp |  |  | scifort_signal_dlti_freqresp |  | signal_dlti.freqresp |
| scifort_signal_dlti_bridge | freqresp_mimo |  |  | scifort_signal_dlti_freqresp_mimo |  | signal_dlti.freqresp_mimo |
| scifort_signal_dlti_bridge | get_status |  |  | scifort_signal_dlti_get_status |  | signal_dlti.get_status |
| scifort_signal_dlti_bridge | gramians |  |  | scifort_signal_dlti_gramians |  | signal_dlti.gramians |
| scifort_signal_dlti_bridge | impulse |  |  | scifort_signal_dlti_impulse |  | signal_dlti.impulse |
| scifort_signal_dlti_bridge | minreal |  |  | scifort_signal_dlti_minreal |  | signal_dlti.minreal |
| scifort_signal_dlti_bridge | ninputs |  |  | scifort_signal_dlti_ninputs |  | signal_dlti.ninputs |
| scifort_signal_dlti_bridge | noutputs |  |  | scifort_signal_dlti_noutputs |  | signal_dlti.noutputs |
| scifort_signal_dlti_bridge | nstates |  |  | scifort_signal_dlti_nstates |  | signal_dlti.nstates |
| scifort_signal_dlti_bridge | observability |  |  | scifort_signal_dlti_observability |  | signal_dlti.observability |
| scifort_signal_dlti_bridge | output_complex_matrix |  |  | scifort_signal_dlti_output_complex_matrix |  | signal_dlti.output_complex_matrix |
| scifort_signal_dlti_bridge | output_complex_vector |  |  | scifort_signal_dlti_output_complex_vector |  | signal_dlti.output_complex_vector |
| scifort_signal_dlti_bridge | output_real_matrix |  |  | scifort_signal_dlti_output_real_matrix |  | signal_dlti.output_real_matrix |
| scifort_signal_dlti_bridge | output_real_vector |  |  | scifort_signal_dlti_output_real_vector |  | signal_dlti.output_real_vector |
| scifort_signal_dlti_bridge | parallel |  |  | scifort_signal_dlti_parallel |  | signal_dlti.parallel |
| scifort_signal_dlti_bridge | sampling_interval |  |  | scifort_signal_dlti_sampling_interval |  | signal_dlti.sampling_interval |
| scifort_signal_dlti_bridge | select_io |  |  | scifort_signal_dlti_select_io |  | signal_dlti.select_io |
| scifort_signal_dlti_bridge | series |  |  | scifort_signal_dlti_series |  | signal_dlti.series |
| scifort_signal_dlti_bridge | stable |  |  | scifort_signal_dlti_stable |  | signal_dlti.stable |
| scifort_signal_dlti_bridge | step |  |  | scifort_signal_dlti_step |  | signal_dlti.step |
| scifort_signal_dlti_bridge | stored_a |  |  | scifort_signal_dlti_stored_a |  | signal_dlti.stored_a |
| scifort_signal_dlti_bridge | stored_b |  |  | scifort_signal_dlti_stored_b |  | signal_dlti.stored_b |
| scifort_signal_dlti_bridge | stored_c |  |  | scifort_signal_dlti_stored_c |  | signal_dlti.stored_c |
| scifort_signal_dlti_bridge | stored_d |  |  | scifort_signal_dlti_stored_d |  | signal_dlti.stored_d |
| scifort_signal_dlti_bridge | stored_denominator |  |  | scifort_signal_dlti_stored_denominator |  | signal_dlti.stored_denominator |
| scifort_signal_dlti_bridge | stored_gain |  |  | scifort_signal_dlti_stored_gain |  | signal_dlti.stored_gain |
| scifort_signal_dlti_bridge | stored_numerator |  |  | scifort_signal_dlti_stored_numerator |  | signal_dlti.stored_numerator |
| scifort_signal_dlti_bridge | stored_poles |  |  | scifort_signal_dlti_stored_poles |  | signal_dlti.stored_poles |
| scifort_signal_dlti_bridge | stored_representation |  |  | scifort_signal_dlti_stored_representation |  | signal_dlti.stored_representation |
| scifort_signal_dlti_bridge | stored_zeros |  |  | scifort_signal_dlti_stored_zeros |  | signal_dlti.stored_zeros |
| scifort_signal_dlti_bridge | to_ss |  |  | scifort_signal_dlti_to_ss |  | signal_dlti.to_ss |
| scifort_signal_dlti_bridge | to_tf |  |  | scifort_signal_dlti_to_tf |  | signal_dlti.to_tf |
| scifort_signal_dlti_bridge | to_zpk |  |  | scifort_signal_dlti_to_zpk |  | signal_dlti.to_zpk |
| scifort_signal_dpss_bridge | dpss |  |  | scifort_signal_dpss_dpss |  | signal_dpss.dpss |
| scifort_signal_dpss_bridge | dpss_native_default |  |  | scifort_signal_dpss_dpss_native_default |  | signal_dpss.dpss_native_default |
| scifort_signal_ellipap_bridge | ellipap |  |  | scifort_signal_ellipap_ellipap |  | signal_ellipap.ellipap |
| scifort_signal_elliptic_bridge | elliptic_analog_zpk |  |  | scifort_signal_elliptic_elliptic_analog_zpk |  | signal_elliptic.elliptic_analog_zpk |
| scifort_signal_elliptic_bridge | elliptic_k |  |  | scifort_signal_elliptic_elliptic_k |  | signal_elliptic.elliptic_k |
| scifort_signal_elliptic_bridge | elliptic_k_complement |  |  | scifort_signal_elliptic_elliptic_k_complement |  | signal_elliptic.elliptic_k_complement |
| scifort_signal_fftconvolution_bridge | fftconvolve_complex |  |  | scifort_signal_fftconvolution_fftconvolve_complex |  | signal_fftconvolution.fftconvolve_complex |
| scifort_signal_fftconvolution_bridge | fftconvolve_complex_real |  |  | scifort_signal_fftconvolution_fftconvolve_complex_real |  | signal_fftconvolution.fftconvolve_complex_real |
| scifort_signal_fftconvolution_bridge | fftconvolve_flat |  |  | scifort_signal_fftconvolution_fftconvolve_flat |  | signal_fftconvolution.fftconvolve_flat |
| scifort_signal_fftconvolution_bridge | fftconvolve_nd_cc |  |  | scifort_signal_fftconvolution_fftconvolve_nd_cc |  | signal_fftconvolution.fftconvolve_nd_cc |
| scifort_signal_fftconvolution_bridge | fftconvolve_nd_cr |  |  | scifort_signal_fftconvolution_fftconvolve_nd_cr |  | signal_fftconvolution.fftconvolve_nd_cr |
| scifort_signal_fftconvolution_bridge | fftconvolve_nd_rc |  |  | scifort_signal_fftconvolution_fftconvolve_nd_rc |  | signal_fftconvolution.fftconvolve_nd_rc |
| scifort_signal_fftconvolution_bridge | fftconvolve_nd_rr |  |  | scifort_signal_fftconvolution_fftconvolve_nd_rr |  | signal_fftconvolution.fftconvolve_nd_rr |
| scifort_signal_fftconvolution_bridge | fftconvolve_r2_complex |  |  | scifort_signal_fftconvolution_fftconvolve_r2_complex |  | signal_fftconvolution.fftconvolve_r2_complex |
| scifort_signal_fftconvolution_bridge | fftconvolve_r2_complex_real |  |  | scifort_signal_fftconvolution_fftconvolve_r2_complex_real |  | signal_fftconvolution.fftconvolve_r2_complex_real |
| scifort_signal_fftconvolution_bridge | fftconvolve_r2_real |  |  | scifort_signal_fftconvolution_fftconvolve_r2_real |  | signal_fftconvolution.fftconvolve_r2_real |
| scifort_signal_fftconvolution_bridge | fftconvolve_r2_real_complex |  |  | scifort_signal_fftconvolution_fftconvolve_r2_real_complex |  | signal_fftconvolution.fftconvolve_r2_real_complex |
| scifort_signal_fftconvolution_bridge | fftconvolve_r3_complex |  |  | scifort_signal_fftconvolution_fftconvolve_r3_complex |  | signal_fftconvolution.fftconvolve_r3_complex |
| scifort_signal_fftconvolution_bridge | fftconvolve_r3_complex_real |  |  | scifort_signal_fftconvolution_fftconvolve_r3_complex_real |  | signal_fftconvolution.fftconvolve_r3_complex_real |
| scifort_signal_fftconvolution_bridge | fftconvolve_r3_real |  |  | scifort_signal_fftconvolution_fftconvolve_r3_real |  | signal_fftconvolution.fftconvolve_r3_real |
| scifort_signal_fftconvolution_bridge | fftconvolve_r3_real_complex |  |  | scifort_signal_fftconvolution_fftconvolve_r3_real_complex |  | signal_fftconvolution.fftconvolve_r3_real_complex |
| scifort_signal_fftconvolution_bridge | fftconvolve_real |  |  | scifort_signal_fftconvolution_fftconvolve_real |  | signal_fftconvolution.fftconvolve_real |
| scifort_signal_fftconvolution_bridge | fftconvolve_real_complex |  |  | scifort_signal_fftconvolution_fftconvolve_real_complex |  | signal_fftconvolution.fftconvolve_real_complex |
| scifort_signal_fftconvolution_bridge | oaconvolve_complex |  |  | scifort_signal_fftconvolution_oaconvolve_complex |  | signal_fftconvolution.oaconvolve_complex |
| scifort_signal_fftconvolution_bridge | oaconvolve_complex_real |  |  | scifort_signal_fftconvolution_oaconvolve_complex_real |  | signal_fftconvolution.oaconvolve_complex_real |
| scifort_signal_fftconvolution_bridge | oaconvolve_nd_cc |  |  | scifort_signal_fftconvolution_oaconvolve_nd_cc |  | signal_fftconvolution.oaconvolve_nd_cc |
| scifort_signal_fftconvolution_bridge | oaconvolve_nd_cr |  |  | scifort_signal_fftconvolution_oaconvolve_nd_cr |  | signal_fftconvolution.oaconvolve_nd_cr |
| scifort_signal_fftconvolution_bridge | oaconvolve_nd_rc |  |  | scifort_signal_fftconvolution_oaconvolve_nd_rc |  | signal_fftconvolution.oaconvolve_nd_rc |
| scifort_signal_fftconvolution_bridge | oaconvolve_nd_rr |  |  | scifort_signal_fftconvolution_oaconvolve_nd_rr |  | signal_fftconvolution.oaconvolve_nd_rr |
| scifort_signal_fftconvolution_bridge | oaconvolve_real |  |  | scifort_signal_fftconvolution_oaconvolve_real |  | signal_fftconvolution.oaconvolve_real |
| scifort_signal_fftconvolution_bridge | oaconvolve_real_complex |  |  | scifort_signal_fftconvolution_oaconvolve_real_complex |  | signal_fftconvolution.oaconvolve_real_complex |
| scifort_signal_filt_nd_bridge | filtfilt_nd_complex |  |  | scifort_signal_filt_nd_filtfilt_nd_complex |  | signal_filt_nd.filtfilt_nd_complex |
| scifort_signal_filt_nd_bridge | filtfilt_nd_complex_real_input |  |  | scifort_signal_filt_nd_filtfilt_nd_complex_real_input |  | signal_filt_nd.filtfilt_nd_complex_real_input |
| scifort_signal_filt_nd_bridge | filtfilt_nd_mixed_crc |  |  | scifort_signal_filt_nd_filtfilt_nd_mixed_crc |  | signal_filt_nd.filtfilt_nd_mixed_crc |
| scifort_signal_filt_nd_bridge | filtfilt_nd_mixed_crr |  |  | scifort_signal_filt_nd_filtfilt_nd_mixed_crr |  | signal_filt_nd.filtfilt_nd_mixed_crr |
| scifort_signal_filt_nd_bridge | filtfilt_nd_mixed_rcc |  |  | scifort_signal_filt_nd_filtfilt_nd_mixed_rcc |  | signal_filt_nd.filtfilt_nd_mixed_rcc |
| scifort_signal_filt_nd_bridge | filtfilt_nd_mixed_rcr |  |  | scifort_signal_filt_nd_filtfilt_nd_mixed_rcr |  | signal_filt_nd.filtfilt_nd_mixed_rcr |
| scifort_signal_filt_nd_bridge | filtfilt_nd_mixed_rrc |  |  | scifort_signal_filt_nd_filtfilt_nd_mixed_rrc |  | signal_filt_nd.filtfilt_nd_mixed_rrc |
| scifort_signal_filt_nd_bridge | filtfilt_nd_real |  |  | scifort_signal_filt_nd_filtfilt_nd_real |  | signal_filt_nd.filtfilt_nd_real |
| scifort_signal_filt_nd_bridge | sosfiltfilt_nd_complex |  |  | scifort_signal_filt_nd_sosfiltfilt_nd_complex |  | signal_filt_nd.sosfiltfilt_nd_complex |
| scifort_signal_filt_nd_bridge | sosfiltfilt_nd_complex_sos_real_input |  |  | scifort_signal_filt_nd_sosfiltfilt_nd_complex_sos_real_input |  | signal_filt_nd.sosfiltfilt_nd_complex_sos_real_input |
| scifort_signal_filt_nd_bridge | sosfiltfilt_nd_real |  |  | scifort_signal_filt_nd_sosfiltfilt_nd_real |  | signal_filt_nd.sosfiltfilt_nd_real |
| scifort_signal_filt_nd_bridge | sosfiltfilt_nd_real_sos_complex_input |  |  | scifort_signal_filt_nd_sosfiltfilt_nd_real_sos_complex_input |  | signal_filt_nd.sosfiltfilt_nd_real_sos_complex_input |
| scifort_signal_filter_bridge | lfilter_complex |  |  | scifort_signal_filter_lfilter_complex |  | signal_filter.lfilter_complex |
| scifort_signal_filter_bridge | lfilter_matrix_complex |  |  | scifort_signal_filter_lfilter_matrix_complex |  | signal_filter.lfilter_matrix_complex |
| scifort_signal_filter_bridge | lfilter_matrix_real |  |  | scifort_signal_filter_lfilter_matrix_real |  | signal_filter.lfilter_matrix_real |
| scifort_signal_filter_bridge | lfilter_mixed_ccr_1d |  |  | scifort_signal_filter_lfilter_mixed_ccr_1d |  | signal_filter.lfilter_mixed_ccr_1d |
| scifort_signal_filter_bridge | lfilter_mixed_ccr_2d |  |  | scifort_signal_filter_lfilter_mixed_ccr_2d |  | signal_filter.lfilter_mixed_ccr_2d |
| scifort_signal_filter_bridge | lfilter_mixed_ccr_3d |  |  | scifort_signal_filter_lfilter_mixed_ccr_3d |  | signal_filter.lfilter_mixed_ccr_3d |
| scifort_signal_filter_bridge | lfilter_mixed_crc_1d |  |  | scifort_signal_filter_lfilter_mixed_crc_1d |  | signal_filter.lfilter_mixed_crc_1d |
| scifort_signal_filter_bridge | lfilter_mixed_crc_2d |  |  | scifort_signal_filter_lfilter_mixed_crc_2d |  | signal_filter.lfilter_mixed_crc_2d |
| scifort_signal_filter_bridge | lfilter_mixed_crc_3d |  |  | scifort_signal_filter_lfilter_mixed_crc_3d |  | signal_filter.lfilter_mixed_crc_3d |
| scifort_signal_filter_bridge | lfilter_mixed_crr_1d |  |  | scifort_signal_filter_lfilter_mixed_crr_1d |  | signal_filter.lfilter_mixed_crr_1d |
| scifort_signal_filter_bridge | lfilter_mixed_crr_2d |  |  | scifort_signal_filter_lfilter_mixed_crr_2d |  | signal_filter.lfilter_mixed_crr_2d |
| scifort_signal_filter_bridge | lfilter_mixed_crr_3d |  |  | scifort_signal_filter_lfilter_mixed_crr_3d |  | signal_filter.lfilter_mixed_crr_3d |
| scifort_signal_filter_bridge | lfilter_mixed_rcc_1d |  |  | scifort_signal_filter_lfilter_mixed_rcc_1d |  | signal_filter.lfilter_mixed_rcc_1d |
| scifort_signal_filter_bridge | lfilter_mixed_rcc_2d |  |  | scifort_signal_filter_lfilter_mixed_rcc_2d |  | signal_filter.lfilter_mixed_rcc_2d |
| scifort_signal_filter_bridge | lfilter_mixed_rcc_3d |  |  | scifort_signal_filter_lfilter_mixed_rcc_3d |  | signal_filter.lfilter_mixed_rcc_3d |
| scifort_signal_filter_bridge | lfilter_mixed_rcr_1d |  |  | scifort_signal_filter_lfilter_mixed_rcr_1d |  | signal_filter.lfilter_mixed_rcr_1d |
| scifort_signal_filter_bridge | lfilter_mixed_rcr_2d |  |  | scifort_signal_filter_lfilter_mixed_rcr_2d |  | signal_filter.lfilter_mixed_rcr_2d |
| scifort_signal_filter_bridge | lfilter_mixed_rcr_3d |  |  | scifort_signal_filter_lfilter_mixed_rcr_3d |  | signal_filter.lfilter_mixed_rcr_3d |
| scifort_signal_filter_bridge | lfilter_mixed_rrc_1d |  |  | scifort_signal_filter_lfilter_mixed_rrc_1d |  | signal_filter.lfilter_mixed_rrc_1d |
| scifort_signal_filter_bridge | lfilter_mixed_rrc_2d |  |  | scifort_signal_filter_lfilter_mixed_rrc_2d |  | signal_filter.lfilter_mixed_rrc_2d |
| scifort_signal_filter_bridge | lfilter_mixed_rrc_3d |  |  | scifort_signal_filter_lfilter_mixed_rrc_3d |  | signal_filter.lfilter_mixed_rrc_3d |
| scifort_signal_filter_bridge | lfilter_nd_complex |  |  | scifort_signal_filter_lfilter_nd_complex |  | signal_filter.lfilter_nd_complex |
| scifort_signal_filter_bridge | lfilter_nd_mixed_ccr |  |  | scifort_signal_filter_lfilter_nd_mixed_ccr |  | signal_filter.lfilter_nd_mixed_ccr |
| scifort_signal_filter_bridge | lfilter_nd_mixed_crc |  |  | scifort_signal_filter_lfilter_nd_mixed_crc |  | signal_filter.lfilter_nd_mixed_crc |
| scifort_signal_filter_bridge | lfilter_nd_mixed_crr |  |  | scifort_signal_filter_lfilter_nd_mixed_crr |  | signal_filter.lfilter_nd_mixed_crr |
| scifort_signal_filter_bridge | lfilter_nd_mixed_rcc |  |  | scifort_signal_filter_lfilter_nd_mixed_rcc |  | signal_filter.lfilter_nd_mixed_rcc |
| scifort_signal_filter_bridge | lfilter_nd_mixed_rcr |  |  | scifort_signal_filter_lfilter_nd_mixed_rcr |  | signal_filter.lfilter_nd_mixed_rcr |
| scifort_signal_filter_bridge | lfilter_nd_mixed_rrc |  |  | scifort_signal_filter_lfilter_nd_mixed_rrc |  | signal_filter.lfilter_nd_mixed_rrc |
| scifort_signal_filter_bridge | lfilter_nd_real |  |  | scifort_signal_filter_lfilter_nd_real |  | signal_filter.lfilter_nd_real |
| scifort_signal_filter_bridge | lfilter_rank3_complex |  |  | scifort_signal_filter_lfilter_rank3_complex |  | signal_filter.lfilter_rank3_complex |
| scifort_signal_filter_bridge | lfilter_rank3_real |  |  | scifort_signal_filter_lfilter_rank3_real |  | signal_filter.lfilter_rank3_real |
| scifort_signal_filter_bridge | lfilter_real |  |  | scifort_signal_filter_lfilter_real |  | signal_filter.lfilter_real |
| scifort_signal_filter_bridge | lfilter_zi_complex |  |  | scifort_signal_filter_lfilter_zi_complex |  | signal_filter.lfilter_zi_complex |
| scifort_signal_filter_bridge | lfilter_zi_real |  |  | scifort_signal_filter_lfilter_zi_real |  | signal_filter.lfilter_zi_real |
| scifort_signal_filter_bridge | lfiltic_complex |  |  | scifort_signal_filter_lfiltic_complex |  | signal_filter.lfiltic_complex |
| scifort_signal_filter_bridge | lfiltic_real |  |  | scifort_signal_filter_lfiltic_real |  | signal_filter.lfiltic_real |
| scifort_signal_filtfilt_bridge | filtfilt_complex |  |  | scifort_signal_filtfilt_filtfilt_complex |  | signal_filtfilt.filtfilt_complex |
| scifort_signal_filtfilt_bridge | filtfilt_matrix_complex |  |  | scifort_signal_filtfilt_filtfilt_matrix_complex |  | signal_filtfilt.filtfilt_matrix_complex |
| scifort_signal_filtfilt_bridge | filtfilt_matrix_real |  |  | scifort_signal_filtfilt_filtfilt_matrix_real |  | signal_filtfilt.filtfilt_matrix_real |
| scifort_signal_filtfilt_bridge | filtfilt_rank3_complex |  |  | scifort_signal_filtfilt_filtfilt_rank3_complex |  | signal_filtfilt.filtfilt_rank3_complex |
| scifort_signal_filtfilt_bridge | filtfilt_rank3_real |  |  | scifort_signal_filtfilt_filtfilt_rank3_real |  | signal_filtfilt.filtfilt_rank3_real |
| scifort_signal_filtfilt_bridge | filtfilt_real |  |  | scifort_signal_filtfilt_filtfilt_real |  | signal_filtfilt.filtfilt_real |
| scifort_signal_filtfilt_bridge | sosfiltfilt_complex |  |  | scifort_signal_filtfilt_sosfiltfilt_complex |  | signal_filtfilt.sosfiltfilt_complex |
| scifort_signal_filtfilt_bridge | sosfiltfilt_matrix_complex |  |  | scifort_signal_filtfilt_sosfiltfilt_matrix_complex |  | signal_filtfilt.sosfiltfilt_matrix_complex |
| scifort_signal_filtfilt_bridge | sosfiltfilt_matrix_real |  |  | scifort_signal_filtfilt_sosfiltfilt_matrix_real |  | signal_filtfilt.sosfiltfilt_matrix_real |
| scifort_signal_filtfilt_bridge | sosfiltfilt_rank3_complex |  |  | scifort_signal_filtfilt_sosfiltfilt_rank3_complex |  | signal_filtfilt.sosfiltfilt_rank3_complex |
| scifort_signal_filtfilt_bridge | sosfiltfilt_rank3_real |  |  | scifort_signal_filtfilt_sosfiltfilt_rank3_real |  | signal_filtfilt.sosfiltfilt_rank3_real |
| scifort_signal_filtfilt_bridge | sosfiltfilt_real |  |  | scifort_signal_filtfilt_sosfiltfilt_real |  | signal_filtfilt.sosfiltfilt_real |
| scifort_signal_filtfilt_bridge | valid_sos_gust_complex |  |  | scifort_signal_filtfilt_valid_sos_gust_complex |  | signal_filtfilt.valid_sos_gust_complex |
| scifort_signal_filtfilt_bridge | valid_sos_gust_real |  |  | scifort_signal_filtfilt_valid_sos_gust_real |  | signal_filtfilt.valid_sos_gust_real |
| scifort_signal_fir2d_bridge | firwin_2d_scalar |  |  | scifort_signal_fir2d_firwin_2d_scalar |  | signal_fir2d.firwin_2d_scalar |
| scifort_signal_fir2d_bridge | firwin_2d_vector |  |  | scifort_signal_fir2d_firwin_2d_vector |  | signal_fir2d.firwin_2d_vector |
| scifort_signal_forward_stream_bridge | create |  |  | scifort_signal_forward_stream_create |  | signal_forward_stream.create |
| scifort_signal_forward_stream_bridge | destroy |  |  | scifort_signal_forward_stream_destroy |  | signal_forward_stream.destroy |
| scifort_signal_forward_stream_bridge | finish |  |  | scifort_signal_forward_stream_finish |  | signal_forward_stream.finish |
| scifort_signal_forward_stream_bridge | frequency_grid |  |  | scifort_signal_forward_stream_frequency_grid |  | signal_forward_stream.frequency_grid |
| scifort_signal_forward_stream_bridge | initialize |  |  | scifort_signal_forward_stream_initialize |  | signal_forward_stream.initialize |
| scifort_signal_forward_stream_bridge | initialize_spectrogram |  |  | scifort_signal_forward_stream_initialize_spectrogram |  | signal_forward_stream.initialize_spectrogram |
| scifort_signal_forward_stream_bridge | push_complex |  |  | scifort_signal_forward_stream_push_complex |  | signal_forward_stream.push_complex |
| scifort_signal_forward_stream_bridge | push_real |  |  | scifort_signal_forward_stream_push_real |  | signal_forward_stream.push_real |
| scifort_signal_forward_stream_bridge | spectrogram_finish |  |  | scifort_signal_forward_stream_spectrogram_finish |  | signal_forward_stream.spectrogram_finish |
| scifort_signal_forward_stream_bridge | spectrogram_push_complex |  |  | scifort_signal_forward_stream_spectrogram_push_complex |  | signal_forward_stream.spectrogram_push_complex |
| scifort_signal_forward_stream_bridge | spectrogram_push_real |  |  | scifort_signal_forward_stream_spectrogram_push_real |  | signal_forward_stream.spectrogram_push_real |
| scifort_signal_forward_stream_multi_bridge | create |  |  | scifort_signal_forward_stream_multi_create |  | signal_forward_stream_multi.create |
| scifort_signal_forward_stream_multi_bridge | destroy |  |  | scifort_signal_forward_stream_multi_destroy |  | signal_forward_stream_multi.destroy |
| scifort_signal_forward_stream_multi_bridge | finish |  |  | scifort_signal_forward_stream_multi_finish |  | signal_forward_stream_multi.finish |
| scifort_signal_forward_stream_multi_bridge | frequency_grid |  |  | scifort_signal_forward_stream_multi_frequency_grid |  | signal_forward_stream_multi.frequency_grid |
| scifort_signal_forward_stream_multi_bridge | initialize |  |  | scifort_signal_forward_stream_multi_initialize |  | signal_forward_stream_multi.initialize |
| scifort_signal_forward_stream_multi_bridge | initialize_spectrogram |  |  | scifort_signal_forward_stream_multi_initialize_spectrogram |  | signal_forward_stream_multi.initialize_spectrogram |
| scifort_signal_forward_stream_multi_bridge | push_complex |  |  | scifort_signal_forward_stream_multi_push_complex |  | signal_forward_stream_multi.push_complex |
| scifort_signal_forward_stream_multi_bridge | push_real |  |  | scifort_signal_forward_stream_multi_push_real |  | signal_forward_stream_multi.push_real |
| scifort_signal_forward_stream_multi_bridge | spectrogram_finish |  |  | scifort_signal_forward_stream_multi_spectrogram_finish |  | signal_forward_stream_multi.spectrogram_finish |
| scifort_signal_forward_stream_multi_bridge | spectrogram_push_complex |  |  | scifort_signal_forward_stream_multi_spectrogram_push_complex |  | signal_forward_stream_multi.spectrogram_push_complex |
| scifort_signal_forward_stream_multi_bridge | spectrogram_push_real |  |  | scifort_signal_forward_stream_multi_spectrogram_push_real |  | signal_forward_stream_multi.spectrogram_push_real |
| scifort_signal_fourier_rate_bridge | evaluate_complex_frequency_window |  |  | scifort_signal_fourier_rate_evaluate_complex_frequency_window |  | signal_fourier_rate.evaluate_complex_frequency_window |
| scifort_signal_fourier_rate_bridge | evaluate_real_frequency_window |  |  | scifort_signal_fourier_rate_evaluate_real_frequency_window |  | signal_fourier_rate.evaluate_real_frequency_window |
| scifort_signal_fourier_rate_bridge | resample_complex |  |  | scifort_signal_fourier_rate_resample_complex |  | signal_fourier_rate.resample_complex |
| scifort_signal_fourier_rate_bridge | resample_nd_c2 |  |  | scifort_signal_fourier_rate_resample_nd_c2 |  | signal_fourier_rate.resample_nd_c2 |
| scifort_signal_fourier_rate_bridge | resample_nd_c3 |  |  | scifort_signal_fourier_rate_resample_nd_c3 |  | signal_fourier_rate.resample_nd_c3 |
| scifort_signal_fourier_rate_bridge | resample_nd_r2 |  |  | scifort_signal_fourier_rate_resample_nd_r2 |  | signal_fourier_rate.resample_nd_r2 |
| scifort_signal_fourier_rate_bridge | resample_nd_r3 |  |  | scifort_signal_fourier_rate_resample_nd_r3 |  | signal_fourier_rate.resample_nd_r3 |
| scifort_signal_fourier_rate_bridge | resample_real |  |  | scifort_signal_fourier_rate_resample_real |  | signal_fourier_rate.resample_real |
| scifort_signal_frequency_transforms_bridge | lp2bp_complex |  |  | scifort_signal_frequency_transforms_lp2bp_complex |  | signal_frequency_transforms.lp2bp_complex |
| scifort_signal_frequency_transforms_bridge | lp2bp_real |  |  | scifort_signal_frequency_transforms_lp2bp_real |  | signal_frequency_transforms.lp2bp_real |
| scifort_signal_frequency_transforms_bridge | lp2bp_zpk_complex_gain |  |  | scifort_signal_frequency_transforms_lp2bp_zpk_complex_gain |  | signal_frequency_transforms.lp2bp_zpk_complex_gain |
| scifort_signal_frequency_transforms_bridge | lp2bp_zpk_real_gain |  |  | scifort_signal_frequency_transforms_lp2bp_zpk_real_gain |  | signal_frequency_transforms.lp2bp_zpk_real_gain |
| scifort_signal_frequency_transforms_bridge | lp2bs_complex |  |  | scifort_signal_frequency_transforms_lp2bs_complex |  | signal_frequency_transforms.lp2bs_complex |
| scifort_signal_frequency_transforms_bridge | lp2bs_real |  |  | scifort_signal_frequency_transforms_lp2bs_real |  | signal_frequency_transforms.lp2bs_real |
| scifort_signal_frequency_transforms_bridge | lp2bs_zpk_complex_gain |  |  | scifort_signal_frequency_transforms_lp2bs_zpk_complex_gain |  | signal_frequency_transforms.lp2bs_zpk_complex_gain |
| scifort_signal_frequency_transforms_bridge | lp2bs_zpk_real_gain |  |  | scifort_signal_frequency_transforms_lp2bs_zpk_real_gain |  | signal_frequency_transforms.lp2bs_zpk_real_gain |
| scifort_signal_frequency_transforms_bridge | lp2hp_complex |  |  | scifort_signal_frequency_transforms_lp2hp_complex |  | signal_frequency_transforms.lp2hp_complex |
| scifort_signal_frequency_transforms_bridge | lp2hp_real |  |  | scifort_signal_frequency_transforms_lp2hp_real |  | signal_frequency_transforms.lp2hp_real |
| scifort_signal_frequency_transforms_bridge | lp2hp_zpk_complex_gain |  |  | scifort_signal_frequency_transforms_lp2hp_zpk_complex_gain |  | signal_frequency_transforms.lp2hp_zpk_complex_gain |
| scifort_signal_frequency_transforms_bridge | lp2hp_zpk_real_gain |  |  | scifort_signal_frequency_transforms_lp2hp_zpk_real_gain |  | signal_frequency_transforms.lp2hp_zpk_real_gain |
| scifort_signal_frequency_transforms_bridge | lp2lp_complex |  |  | scifort_signal_frequency_transforms_lp2lp_complex |  | signal_frequency_transforms.lp2lp_complex |
| scifort_signal_frequency_transforms_bridge | lp2lp_real |  |  | scifort_signal_frequency_transforms_lp2lp_real |  | signal_frequency_transforms.lp2lp_real |
| scifort_signal_frequency_transforms_bridge | lp2lp_zpk_complex_gain |  |  | scifort_signal_frequency_transforms_lp2lp_zpk_complex_gain |  | signal_frequency_transforms.lp2lp_zpk_complex_gain |
| scifort_signal_frequency_transforms_bridge | lp2lp_zpk_real_gain |  |  | scifort_signal_frequency_transforms_lp2lp_zpk_real_gain |  | signal_frequency_transforms.lp2lp_zpk_real_gain |
| scifort_signal_gust_filter_bridge | gust_complex |  |  | scifort_signal_gust_filter_gust_complex |  | signal_gust_filter.gust_complex |
| scifort_signal_gust_filter_bridge | gust_complex_coeff_real_signal |  |  | scifort_signal_gust_filter_gust_complex_coeff_real_signal |  | signal_gust_filter.gust_complex_coeff_real_signal |
| scifort_signal_gust_filter_bridge | gust_real |  |  | scifort_signal_gust_filter_gust_real |  | signal_gust_filter.gust_real |
| scifort_signal_gust_filter_bridge | gust_real_coeff_complex_signal |  |  | scifort_signal_gust_filter_gust_real_coeff_complex_signal |  | signal_gust_filter.gust_real_coeff_complex_signal |
| scifort_signal_gust_filter_bridge | sos_gust_complex |  |  | scifort_signal_gust_filter_sos_gust_complex |  | signal_gust_filter.sos_gust_complex |
| scifort_signal_gust_filter_bridge | sos_gust_complex_coeff_real_signal |  |  | scifort_signal_gust_filter_sos_gust_complex_coeff_real_signal |  | signal_gust_filter.sos_gust_complex_coeff_real_signal |
| scifort_signal_gust_filter_bridge | sos_gust_real |  |  | scifort_signal_gust_filter_sos_gust_real |  | signal_gust_filter.sos_gust_real |
| scifort_signal_gust_filter_bridge | sos_gust_real_coeff_complex_signal |  |  | scifort_signal_gust_filter_sos_gust_real_coeff_complex_signal |  | signal_gust_filter.sos_gust_real_coeff_complex_signal |
| scifort_signal_iir_extra_bridge | buttord_scalar |  |  | scifort_signal_iir_extra_buttord_scalar |  | signal_iir_extra.buttord_scalar |
| scifort_signal_iir_extra_bridge | buttord_vector |  |  | scifort_signal_iir_extra_buttord_vector |  | signal_iir_extra.buttord_vector |
| scifort_signal_iir_extra_bridge | cheb1ord_scalar |  |  | scifort_signal_iir_extra_cheb1ord_scalar |  | signal_iir_extra.cheb1ord_scalar |
| scifort_signal_iir_extra_bridge | cheb1ord_vector |  |  | scifort_signal_iir_extra_cheb1ord_vector |  | signal_iir_extra.cheb1ord_vector |
| scifort_signal_iir_extra_bridge | cheb2ord_scalar |  |  | scifort_signal_iir_extra_cheb2ord_scalar |  | signal_iir_extra.cheb2ord_scalar |
| scifort_signal_iir_extra_bridge | cheb2ord_vector |  |  | scifort_signal_iir_extra_cheb2ord_vector |  | signal_iir_extra.cheb2ord_vector |
| scifort_signal_iir_extra_bridge | cheby2_scalar |  |  | scifort_signal_iir_extra_cheby2_scalar |  | signal_iir_extra.cheby2_scalar |
| scifort_signal_iir_extra_bridge | cheby2_vector |  |  | scifort_signal_iir_extra_cheby2_vector |  | signal_iir_extra.cheby2_vector |
| scifort_signal_iir_extra_bridge | ellip_scalar |  |  | scifort_signal_iir_extra_ellip_scalar |  | signal_iir_extra.ellip_scalar |
| scifort_signal_iir_extra_bridge | ellip_vector |  |  | scifort_signal_iir_extra_ellip_vector |  | signal_iir_extra.ellip_vector |
| scifort_signal_iir_extra_bridge | ellipord_scalar |  |  | scifort_signal_iir_extra_ellipord_scalar |  | signal_iir_extra.ellipord_scalar |
| scifort_signal_iir_extra_bridge | ellipord_vector |  |  | scifort_signal_iir_extra_ellipord_vector |  | signal_iir_extra.ellipord_vector |
| scifort_signal_iir_extra_bridge | gammatone |  |  | scifort_signal_iir_extra_gammatone |  | signal_iir_extra.gammatone |
| scifort_signal_iir_extra_bridge | iircomb |  |  | scifort_signal_iir_extra_iircomb |  | signal_iir_extra.iircomb |
| scifort_signal_iir_extra_bridge | iirdesign_scalar |  |  | scifort_signal_iir_extra_iirdesign_scalar |  | signal_iir_extra.iirdesign_scalar |
| scifort_signal_iir_extra_bridge | iirdesign_vector |  |  | scifort_signal_iir_extra_iirdesign_vector |  | signal_iir_extra.iirdesign_vector |
| scifort_signal_iir_extra_bridge | iirfilter_scalar |  |  | scifort_signal_iir_extra_iirfilter_scalar |  | signal_iir_extra.iirfilter_scalar |
| scifort_signal_iir_extra_bridge | iirfilter_vector |  |  | scifort_signal_iir_extra_iirfilter_vector |  | signal_iir_extra.iirfilter_vector |
| scifort_signal_iir_extra_bridge | iirnotch |  |  | scifort_signal_iir_extra_iirnotch |  | signal_iir_extra.iirnotch |
| scifort_signal_iir_extra_bridge | iirpeak |  |  | scifort_signal_iir_extra_iirpeak |  | signal_iir_extra.iirpeak |
| scifort_signal_inverse_stft_bridge | istft_complex |  |  | scifort_signal_inverse_stft_istft_complex |  | signal_inverse_stft.istft_complex |
| scifort_signal_inverse_stft_bridge | istft_real |  |  | scifort_signal_inverse_stft_istft_real |  | signal_inverse_stft.istft_real |
| scifort_signal_inverse_stft_nd_bridge | istft_into_complex |  |  | scifort_signal_inverse_stft_nd_istft_into_complex |  | signal_inverse_stft_nd.istft_into_complex |
| scifort_signal_inverse_stft_nd_bridge | istft_into_real |  |  | scifort_signal_inverse_stft_nd_istft_into_real |  | signal_inverse_stft_nd.istft_into_real |
| scifort_signal_inverse_stream_bridge | create |  |  | scifort_signal_inverse_stream_create |  | signal_inverse_stream.create |
| scifort_signal_inverse_stream_bridge | destroy |  |  | scifort_signal_inverse_stream_destroy |  | signal_inverse_stream.destroy |
| scifort_signal_inverse_stream_bridge | finish_complex |  |  | scifort_signal_inverse_stream_finish_complex |  | signal_inverse_stream.finish_complex |
| scifort_signal_inverse_stream_bridge | finish_real |  |  | scifort_signal_inverse_stream_finish_real |  | signal_inverse_stream.finish_real |
| scifort_signal_inverse_stream_bridge | initialize |  |  | scifort_signal_inverse_stream_initialize |  | signal_inverse_stream.initialize |
| scifort_signal_inverse_stream_bridge | push_complex |  |  | scifort_signal_inverse_stream_push_complex |  | signal_inverse_stream.push_complex |
| scifort_signal_inverse_stream_bridge | push_real |  |  | scifort_signal_inverse_stream_push_real |  | signal_inverse_stream.push_real |
| scifort_signal_inverse_stream_multi_bridge | create |  |  | scifort_signal_inverse_stream_multi_create |  | signal_inverse_stream_multi.create |
| scifort_signal_inverse_stream_multi_bridge | destroy |  |  | scifort_signal_inverse_stream_multi_destroy |  | signal_inverse_stream_multi.destroy |
| scifort_signal_inverse_stream_multi_bridge | finish_complex |  |  | scifort_signal_inverse_stream_multi_finish_complex |  | signal_inverse_stream_multi.finish_complex |
| scifort_signal_inverse_stream_multi_bridge | finish_real |  |  | scifort_signal_inverse_stream_multi_finish_real |  | signal_inverse_stream_multi.finish_real |
| scifort_signal_inverse_stream_multi_bridge | initialize |  |  | scifort_signal_inverse_stream_multi_initialize |  | signal_inverse_stream_multi.initialize |
| scifort_signal_inverse_stream_multi_bridge | push_complex |  |  | scifort_signal_inverse_stream_multi_push_complex |  | signal_inverse_stream_multi.push_complex |
| scifort_signal_inverse_stream_multi_bridge | push_real |  |  | scifort_signal_inverse_stream_multi_push_real |  | signal_inverse_stream_multi.push_real |
| scifort_signal_lsim_bridge | impulse_ss_complex |  |  | scifort_signal_lsim_impulse_ss_complex |  | signal_lsim.impulse_ss_complex |
| scifort_signal_lsim_bridge | impulse_ss_real |  |  | scifort_signal_lsim_impulse_ss_real |  | signal_lsim.impulse_ss_real |
| scifort_signal_lsim_bridge | impulse_tf_complex |  |  | scifort_signal_lsim_impulse_tf_complex |  | signal_lsim.impulse_tf_complex |
| scifort_signal_lsim_bridge | impulse_tf_real |  |  | scifort_signal_lsim_impulse_tf_real |  | signal_lsim.impulse_tf_real |
| scifort_signal_lsim_bridge | impulse_zpk_complex |  |  | scifort_signal_lsim_impulse_zpk_complex |  | signal_lsim.impulse_zpk_complex |
| scifort_signal_lsim_bridge | impulse_zpk_complex_real_gain |  |  | scifort_signal_lsim_impulse_zpk_complex_real_gain |  | signal_lsim.impulse_zpk_complex_real_gain |
| scifort_signal_lsim_bridge | impulse_zpk_real |  |  | scifort_signal_lsim_impulse_zpk_real |  | signal_lsim.impulse_zpk_real |
| scifort_signal_lsim_bridge | impulse_zpk_real_complex_gain |  |  | scifort_signal_lsim_impulse_zpk_real_complex_gain |  | signal_lsim.impulse_zpk_real_complex_gain |
| scifort_signal_lsim_bridge | lsim_ss_complex |  |  | scifort_signal_lsim_lsim_ss_complex |  | signal_lsim.lsim_ss_complex |
| scifort_signal_lsim_bridge | lsim_ss_complex_real_input |  |  | scifort_signal_lsim_lsim_ss_complex_real_input |  | signal_lsim.lsim_ss_complex_real_input |
| scifort_signal_lsim_bridge | lsim_ss_real |  |  | scifort_signal_lsim_lsim_ss_real |  | signal_lsim.lsim_ss_real |
| scifort_signal_lsim_bridge | lsim_ss_real_complex_input |  |  | scifort_signal_lsim_lsim_ss_real_complex_input |  | signal_lsim.lsim_ss_real_complex_input |
| scifort_signal_lsim_bridge | lsim_tf_complex |  |  | scifort_signal_lsim_lsim_tf_complex |  | signal_lsim.lsim_tf_complex |
| scifort_signal_lsim_bridge | lsim_tf_complex_real_input |  |  | scifort_signal_lsim_lsim_tf_complex_real_input |  | signal_lsim.lsim_tf_complex_real_input |
| scifort_signal_lsim_bridge | lsim_tf_real |  |  | scifort_signal_lsim_lsim_tf_real |  | signal_lsim.lsim_tf_real |
| scifort_signal_lsim_bridge | lsim_tf_real_complex_input |  |  | scifort_signal_lsim_lsim_tf_real_complex_input |  | signal_lsim.lsim_tf_real_complex_input |
| scifort_signal_lsim_bridge | lsim_zpk_complex |  |  | scifort_signal_lsim_lsim_zpk_complex |  | signal_lsim.lsim_zpk_complex |
| scifort_signal_lsim_bridge | lsim_zpk_complex_real_gain |  |  | scifort_signal_lsim_lsim_zpk_complex_real_gain |  | signal_lsim.lsim_zpk_complex_real_gain |
| scifort_signal_lsim_bridge | lsim_zpk_complex_real_gain_real_input |  |  | scifort_signal_lsim_lsim_zpk_complex_real_gain_real_input |  | signal_lsim.lsim_zpk_complex_real_gain_real_input |
| scifort_signal_lsim_bridge | lsim_zpk_complex_real_input |  |  | scifort_signal_lsim_lsim_zpk_complex_real_input |  | signal_lsim.lsim_zpk_complex_real_input |
| scifort_signal_lsim_bridge | lsim_zpk_real |  |  | scifort_signal_lsim_lsim_zpk_real |  | signal_lsim.lsim_zpk_real |
| scifort_signal_lsim_bridge | lsim_zpk_real_complex_gain |  |  | scifort_signal_lsim_lsim_zpk_real_complex_gain |  | signal_lsim.lsim_zpk_real_complex_gain |
| scifort_signal_lsim_bridge | lsim_zpk_real_complex_gain_real_input |  |  | scifort_signal_lsim_lsim_zpk_real_complex_gain_real_input |  | signal_lsim.lsim_zpk_real_complex_gain_real_input |
| scifort_signal_lsim_bridge | lsim_zpk_real_complex_input |  |  | scifort_signal_lsim_lsim_zpk_real_complex_input |  | signal_lsim.lsim_zpk_real_complex_input |
| scifort_signal_lsim_bridge | step_ss_complex |  |  | scifort_signal_lsim_step_ss_complex |  | signal_lsim.step_ss_complex |
| scifort_signal_lsim_bridge | step_ss_real |  |  | scifort_signal_lsim_step_ss_real |  | signal_lsim.step_ss_real |
| scifort_signal_lsim_bridge | step_tf_complex |  |  | scifort_signal_lsim_step_tf_complex |  | signal_lsim.step_tf_complex |
| scifort_signal_lsim_bridge | step_tf_real |  |  | scifort_signal_lsim_step_tf_real |  | signal_lsim.step_tf_real |
| scifort_signal_lsim_bridge | step_zpk_complex |  |  | scifort_signal_lsim_step_zpk_complex |  | signal_lsim.step_zpk_complex |
| scifort_signal_lsim_bridge | step_zpk_complex_real_gain |  |  | scifort_signal_lsim_step_zpk_complex_real_gain |  | signal_lsim.step_zpk_complex_real_gain |
| scifort_signal_lsim_bridge | step_zpk_real |  |  | scifort_signal_lsim_step_zpk_real |  | signal_lsim.step_zpk_real |
| scifort_signal_lsim_bridge | step_zpk_real_complex_gain |  |  | scifort_signal_lsim_step_zpk_real_complex_gain |  | signal_lsim.step_zpk_real_complex_gain |
| scifort_signal_lti_frequency_bridge | bode_complex_ss |  |  | scifort_signal_lti_frequency_bode_complex_ss |  | signal_lti_frequency.bode_complex_ss |
| scifort_signal_lti_frequency_bridge | bode_complex_tf |  |  | scifort_signal_lti_frequency_bode_complex_tf |  | signal_lti_frequency.bode_complex_tf |
| scifort_signal_lti_frequency_bridge | bode_mimo_complex |  |  | scifort_signal_lti_frequency_bode_mimo_complex |  | signal_lti_frequency.bode_mimo_complex |
| scifort_signal_lti_frequency_bridge | bode_mimo_plan |  |  | scifort_signal_lti_frequency_bode_mimo_plan |  | signal_lti_frequency.bode_mimo_plan |
| scifort_signal_lti_frequency_bridge | bode_mimo_real |  |  | scifort_signal_lti_frequency_bode_mimo_real |  | signal_lti_frequency.bode_mimo_real |
| scifort_signal_lti_frequency_bridge | bode_real_ss |  |  | scifort_signal_lti_frequency_bode_real_ss |  | signal_lti_frequency.bode_real_ss |
| scifort_signal_lti_frequency_bridge | bode_real_tf |  |  | scifort_signal_lti_frequency_bode_real_tf |  | signal_lti_frequency.bode_real_tf |
| scifort_signal_lti_frequency_bridge | bode_zpk_cc |  |  | scifort_signal_lti_frequency_bode_zpk_cc |  | signal_lti_frequency.bode_zpk_cc |
| scifort_signal_lti_frequency_bridge | bode_zpk_cr |  |  | scifort_signal_lti_frequency_bode_zpk_cr |  | signal_lti_frequency.bode_zpk_cr |
| scifort_signal_lti_frequency_bridge | bode_zpk_rc |  |  | scifort_signal_lti_frequency_bode_zpk_rc |  | signal_lti_frequency.bode_zpk_rc |
| scifort_signal_lti_frequency_bridge | bode_zpk_rr |  |  | scifort_signal_lti_frequency_bode_zpk_rr |  | signal_lti_frequency.bode_zpk_rr |
| scifort_signal_lti_frequency_bridge | dbode_complex_ss |  |  | scifort_signal_lti_frequency_dbode_complex_ss |  | signal_lti_frequency.dbode_complex_ss |
| scifort_signal_lti_frequency_bridge | dbode_complex_tf |  |  | scifort_signal_lti_frequency_dbode_complex_tf |  | signal_lti_frequency.dbode_complex_tf |
| scifort_signal_lti_frequency_bridge | dbode_mimo_complex |  |  | scifort_signal_lti_frequency_dbode_mimo_complex |  | signal_lti_frequency.dbode_mimo_complex |
| scifort_signal_lti_frequency_bridge | dbode_mimo_plan |  |  | scifort_signal_lti_frequency_dbode_mimo_plan |  | signal_lti_frequency.dbode_mimo_plan |
| scifort_signal_lti_frequency_bridge | dbode_mimo_real |  |  | scifort_signal_lti_frequency_dbode_mimo_real |  | signal_lti_frequency.dbode_mimo_real |
| scifort_signal_lti_frequency_bridge | dbode_real_ss |  |  | scifort_signal_lti_frequency_dbode_real_ss |  | signal_lti_frequency.dbode_real_ss |
| scifort_signal_lti_frequency_bridge | dbode_real_tf |  |  | scifort_signal_lti_frequency_dbode_real_tf |  | signal_lti_frequency.dbode_real_tf |
| scifort_signal_lti_frequency_bridge | dbode_zpk_cc |  |  | scifort_signal_lti_frequency_dbode_zpk_cc |  | signal_lti_frequency.dbode_zpk_cc |
| scifort_signal_lti_frequency_bridge | dbode_zpk_cr |  |  | scifort_signal_lti_frequency_dbode_zpk_cr |  | signal_lti_frequency.dbode_zpk_cr |
| scifort_signal_lti_frequency_bridge | dbode_zpk_rc |  |  | scifort_signal_lti_frequency_dbode_zpk_rc |  | signal_lti_frequency.dbode_zpk_rc |
| scifort_signal_lti_frequency_bridge | dbode_zpk_rr |  |  | scifort_signal_lti_frequency_dbode_zpk_rr |  | signal_lti_frequency.dbode_zpk_rr |
| scifort_signal_lti_frequency_bridge | dfreqresp_complex_ss |  |  | scifort_signal_lti_frequency_dfreqresp_complex_ss |  | signal_lti_frequency.dfreqresp_complex_ss |
| scifort_signal_lti_frequency_bridge | dfreqresp_complex_tf |  |  | scifort_signal_lti_frequency_dfreqresp_complex_tf |  | signal_lti_frequency.dfreqresp_complex_tf |
| scifort_signal_lti_frequency_bridge | dfreqresp_mimo_complex |  |  | scifort_signal_lti_frequency_dfreqresp_mimo_complex |  | signal_lti_frequency.dfreqresp_mimo_complex |
| scifort_signal_lti_frequency_bridge | dfreqresp_mimo_plan |  |  | scifort_signal_lti_frequency_dfreqresp_mimo_plan |  | signal_lti_frequency.dfreqresp_mimo_plan |
| scifort_signal_lti_frequency_bridge | dfreqresp_mimo_real |  |  | scifort_signal_lti_frequency_dfreqresp_mimo_real |  | signal_lti_frequency.dfreqresp_mimo_real |
| scifort_signal_lti_frequency_bridge | dfreqresp_real_ss |  |  | scifort_signal_lti_frequency_dfreqresp_real_ss |  | signal_lti_frequency.dfreqresp_real_ss |
| scifort_signal_lti_frequency_bridge | dfreqresp_real_tf |  |  | scifort_signal_lti_frequency_dfreqresp_real_tf |  | signal_lti_frequency.dfreqresp_real_tf |
| scifort_signal_lti_frequency_bridge | dfreqresp_zpk_cc |  |  | scifort_signal_lti_frequency_dfreqresp_zpk_cc |  | signal_lti_frequency.dfreqresp_zpk_cc |
| scifort_signal_lti_frequency_bridge | dfreqresp_zpk_cr |  |  | scifort_signal_lti_frequency_dfreqresp_zpk_cr |  | signal_lti_frequency.dfreqresp_zpk_cr |
| scifort_signal_lti_frequency_bridge | dfreqresp_zpk_rc |  |  | scifort_signal_lti_frequency_dfreqresp_zpk_rc |  | signal_lti_frequency.dfreqresp_zpk_rc |
| scifort_signal_lti_frequency_bridge | dfreqresp_zpk_rr |  |  | scifort_signal_lti_frequency_dfreqresp_zpk_rr |  | signal_lti_frequency.dfreqresp_zpk_rr |
| scifort_signal_lti_frequency_bridge | freqresp_complex_ss |  |  | scifort_signal_lti_frequency_freqresp_complex_ss |  | signal_lti_frequency.freqresp_complex_ss |
| scifort_signal_lti_frequency_bridge | freqresp_complex_tf |  |  | scifort_signal_lti_frequency_freqresp_complex_tf |  | signal_lti_frequency.freqresp_complex_tf |
| scifort_signal_lti_frequency_bridge | freqresp_mimo_complex |  |  | scifort_signal_lti_frequency_freqresp_mimo_complex |  | signal_lti_frequency.freqresp_mimo_complex |
| scifort_signal_lti_frequency_bridge | freqresp_mimo_plan |  |  | scifort_signal_lti_frequency_freqresp_mimo_plan |  | signal_lti_frequency.freqresp_mimo_plan |
| scifort_signal_lti_frequency_bridge | freqresp_mimo_real |  |  | scifort_signal_lti_frequency_freqresp_mimo_real |  | signal_lti_frequency.freqresp_mimo_real |
| scifort_signal_lti_frequency_bridge | freqresp_real_ss |  |  | scifort_signal_lti_frequency_freqresp_real_ss |  | signal_lti_frequency.freqresp_real_ss |
| scifort_signal_lti_frequency_bridge | freqresp_real_tf |  |  | scifort_signal_lti_frequency_freqresp_real_tf |  | signal_lti_frequency.freqresp_real_tf |
| scifort_signal_lti_frequency_bridge | freqresp_zpk_cc |  |  | scifort_signal_lti_frequency_freqresp_zpk_cc |  | signal_lti_frequency.freqresp_zpk_cc |
| scifort_signal_lti_frequency_bridge | freqresp_zpk_cr |  |  | scifort_signal_lti_frequency_freqresp_zpk_cr |  | signal_lti_frequency.freqresp_zpk_cr |
| scifort_signal_lti_frequency_bridge | freqresp_zpk_rc |  |  | scifort_signal_lti_frequency_freqresp_zpk_rc |  | signal_lti_frequency.freqresp_zpk_rc |
| scifort_signal_lti_frequency_bridge | freqresp_zpk_rr |  |  | scifort_signal_lti_frequency_freqresp_zpk_rr |  | signal_lti_frequency.freqresp_zpk_rr |
| scifort_signal_lti_frequency_bridge | plan_analog_log_range |  |  | scifort_signal_lti_frequency_plan_analog_log_range |  | signal_lti_frequency.plan_analog_log_range |
| scifort_signal_lti_frequency_bridge | plan_br |  |  | scifort_signal_lti_frequency_plan_br |  | signal_lti_frequency.plan_br |
| scifort_signal_lti_frequency_bridge | plan_cr |  |  | scifort_signal_lti_frequency_plan_cr |  | signal_lti_frequency.plan_cr |
| scifort_signal_lti_frequency_bridge | plan_create |  |  | scifort_signal_lti_frequency_plan_create |  | signal_lti_frequency.plan_create |
| scifort_signal_lti_frequency_bridge | plan_d |  |  | scifort_signal_lti_frequency_plan_d |  | signal_lti_frequency.plan_d |
| scifort_signal_lti_frequency_bridge | plan_destroy |  |  | scifort_signal_lti_frequency_plan_destroy |  | signal_lti_frequency.plan_destroy |
| scifort_signal_lti_frequency_bridge | plan_h |  |  | scifort_signal_lti_frequency_plan_h |  | signal_lti_frequency.plan_h |
| scifort_signal_lti_frequency_bridge | plan_method |  |  | scifort_signal_lti_frequency_plan_method |  | signal_lti_frequency.plan_method |
| scifort_signal_lti_frequency_bridge | plan_status |  |  | scifort_signal_lti_frequency_plan_status |  | signal_lti_frequency.plan_status |
| scifort_signal_lti_frequency_bridge | prepare_mimo_frequency_complex |  |  | scifort_signal_lti_frequency_prepare_mimo_frequency_complex |  | signal_lti_frequency.prepare_mimo_frequency_complex |
| scifort_signal_lti_frequency_bridge | prepare_mimo_frequency_real |  |  | scifort_signal_lti_frequency_prepare_mimo_frequency_real |  | signal_lti_frequency.prepare_mimo_frequency_real |
| scifort_signal_matrix_exp_bridge | matrix_exp_pade |  |  | scifort_signal_matrix_exp_matrix_exp_pade |  | signal_matrix_exp.matrix_exp_pade |
| scifort_signal_multirate_bridge | decimate_complex |  |  | scifort_signal_multirate_decimate_complex |  | signal_multirate.decimate_complex |
| scifort_signal_multirate_bridge | decimate_complex_sos |  |  | scifort_signal_multirate_decimate_complex_sos |  | signal_multirate.decimate_complex_sos |
| scifort_signal_multirate_bridge | decimate_nd_c2 |  |  | scifort_signal_multirate_decimate_nd_c2 |  | signal_multirate.decimate_nd_c2 |
| scifort_signal_multirate_bridge | decimate_nd_c3 |  |  | scifort_signal_multirate_decimate_nd_c3 |  | signal_multirate.decimate_nd_c3 |
| scifort_signal_multirate_bridge | decimate_nd_complex_sos2 |  |  | scifort_signal_multirate_decimate_nd_complex_sos2 |  | signal_multirate.decimate_nd_complex_sos2 |
| scifort_signal_multirate_bridge | decimate_nd_complex_sos3 |  |  | scifort_signal_multirate_decimate_nd_complex_sos3 |  | signal_multirate.decimate_nd_complex_sos3 |
| scifort_signal_multirate_bridge | decimate_nd_r2 |  |  | scifort_signal_multirate_decimate_nd_r2 |  | signal_multirate.decimate_nd_r2 |
| scifort_signal_multirate_bridge | decimate_nd_r3 |  |  | scifort_signal_multirate_decimate_nd_r3 |  | signal_multirate.decimate_nd_r3 |
| scifort_signal_multirate_bridge | decimate_nd_rc2 |  |  | scifort_signal_multirate_decimate_nd_rc2 |  | signal_multirate.decimate_nd_rc2 |
| scifort_signal_multirate_bridge | decimate_nd_rc3 |  |  | scifort_signal_multirate_decimate_nd_rc3 |  | signal_multirate.decimate_nd_rc3 |
| scifort_signal_multirate_bridge | decimate_nd_real_complex_sos2 |  |  | scifort_signal_multirate_decimate_nd_real_complex_sos2 |  | signal_multirate.decimate_nd_real_complex_sos2 |
| scifort_signal_multirate_bridge | decimate_nd_real_complex_sos3 |  |  | scifort_signal_multirate_decimate_nd_real_complex_sos3 |  | signal_multirate.decimate_nd_real_complex_sos3 |
| scifort_signal_multirate_bridge | decimate_real |  |  | scifort_signal_multirate_decimate_real |  | signal_multirate.decimate_real |
| scifort_signal_multirate_bridge | decimate_real_complex_sos |  |  | scifort_signal_multirate_decimate_real_complex_sos |  | signal_multirate.decimate_real_complex_sos |
| scifort_signal_multirate_bridge | decimate_real_complex_tf |  |  | scifort_signal_multirate_decimate_real_complex_tf |  | signal_multirate.decimate_real_complex_tf |
| scifort_signal_multirate_bridge | resample_poly_complex |  |  | scifort_signal_multirate_resample_poly_complex |  | signal_multirate.resample_poly_complex |
| scifort_signal_multirate_bridge | resample_poly_complex_taps |  |  | scifort_signal_multirate_resample_poly_complex_taps |  | signal_multirate.resample_poly_complex_taps |
| scifort_signal_multirate_bridge | resample_poly_ctaps_nd_c2 |  |  | scifort_signal_multirate_resample_poly_ctaps_nd_c2 |  | signal_multirate.resample_poly_ctaps_nd_c2 |
| scifort_signal_multirate_bridge | resample_poly_ctaps_nd_c3 |  |  | scifort_signal_multirate_resample_poly_ctaps_nd_c3 |  | signal_multirate.resample_poly_ctaps_nd_c3 |
| scifort_signal_multirate_bridge | resample_poly_ctaps_nd_r2 |  |  | scifort_signal_multirate_resample_poly_ctaps_nd_r2 |  | signal_multirate.resample_poly_ctaps_nd_r2 |
| scifort_signal_multirate_bridge | resample_poly_ctaps_nd_r3 |  |  | scifort_signal_multirate_resample_poly_ctaps_nd_r3 |  | signal_multirate.resample_poly_ctaps_nd_r3 |
| scifort_signal_multirate_bridge | resample_poly_nd_c2 |  |  | scifort_signal_multirate_resample_poly_nd_c2 |  | signal_multirate.resample_poly_nd_c2 |
| scifort_signal_multirate_bridge | resample_poly_nd_c3 |  |  | scifort_signal_multirate_resample_poly_nd_c3 |  | signal_multirate.resample_poly_nd_c3 |
| scifort_signal_multirate_bridge | resample_poly_nd_r2 |  |  | scifort_signal_multirate_resample_poly_nd_r2 |  | signal_multirate.resample_poly_nd_r2 |
| scifort_signal_multirate_bridge | resample_poly_nd_r3 |  |  | scifort_signal_multirate_resample_poly_nd_r3 |  | signal_multirate.resample_poly_nd_r3 |
| scifort_signal_multirate_bridge | resample_poly_real |  |  | scifort_signal_multirate_resample_poly_real |  | signal_multirate.resample_poly_real |
| scifort_signal_multirate_bridge | resample_poly_real_taps |  |  | scifort_signal_multirate_resample_poly_real_taps |  | signal_multirate.resample_poly_real_taps |
| scifort_signal_multirate_bridge | upfirdn_cc |  |  | scifort_signal_multirate_upfirdn_cc |  | signal_multirate.upfirdn_cc |
| scifort_signal_multirate_bridge | upfirdn_cr |  |  | scifort_signal_multirate_upfirdn_cr |  | signal_multirate.upfirdn_cr |
| scifort_signal_multirate_bridge | upfirdn_nd_cc2 |  |  | scifort_signal_multirate_upfirdn_nd_cc2 |  | signal_multirate.upfirdn_nd_cc2 |
| scifort_signal_multirate_bridge | upfirdn_nd_cc3 |  |  | scifort_signal_multirate_upfirdn_nd_cc3 |  | signal_multirate.upfirdn_nd_cc3 |
| scifort_signal_multirate_bridge | upfirdn_nd_cr2 |  |  | scifort_signal_multirate_upfirdn_nd_cr2 |  | signal_multirate.upfirdn_nd_cr2 |
| scifort_signal_multirate_bridge | upfirdn_nd_cr3 |  |  | scifort_signal_multirate_upfirdn_nd_cr3 |  | signal_multirate.upfirdn_nd_cr3 |
| scifort_signal_multirate_bridge | upfirdn_nd_rc2 |  |  | scifort_signal_multirate_upfirdn_nd_rc2 |  | signal_multirate.upfirdn_nd_rc2 |
| scifort_signal_multirate_bridge | upfirdn_nd_rc3 |  |  | scifort_signal_multirate_upfirdn_nd_rc3 |  | signal_multirate.upfirdn_nd_rc3 |
| scifort_signal_multirate_bridge | upfirdn_nd_rr2 |  |  | scifort_signal_multirate_upfirdn_nd_rr2 |  | signal_multirate.upfirdn_nd_rr2 |
| scifort_signal_multirate_bridge | upfirdn_nd_rr3 |  |  | scifort_signal_multirate_upfirdn_nd_rr3 |  | signal_multirate.upfirdn_nd_rr3 |
| scifort_signal_multirate_bridge | upfirdn_rc |  |  | scifort_signal_multirate_upfirdn_rc |  | signal_multirate.upfirdn_rc |
| scifort_signal_multirate_bridge | upfirdn_rr |  |  | scifort_signal_multirate_upfirdn_rr |  | signal_multirate.upfirdn_rr |
| scifort_signal_overlap_checks_bridge | check_cola_named |  |  | scifort_signal_overlap_checks_check_cola_named |  | signal_overlap_checks.check_cola_named |
| scifort_signal_overlap_checks_bridge | check_cola_values |  |  | scifort_signal_overlap_checks_check_cola_values |  | signal_overlap_checks.check_cola_values |
| scifort_signal_overlap_checks_bridge | check_nola_named |  |  | scifort_signal_overlap_checks_check_nola_named |  | signal_overlap_checks.check_nola_named |
| scifort_signal_overlap_checks_bridge | check_nola_values |  |  | scifort_signal_overlap_checks_check_nola_values |  | signal_overlap_checks.check_nola_values |
| scifort_signal_partial_fraction_bridge | invres_complex |  |  | scifort_signal_partial_fraction_invres_complex |  | signal_partial_fraction.invres_complex |
| scifort_signal_partial_fraction_bridge | invres_real_direct |  |  | scifort_signal_partial_fraction_invres_real_direct |  | signal_partial_fraction.invres_real_direct |
| scifort_signal_partial_fraction_bridge | invresz_complex |  |  | scifort_signal_partial_fraction_invresz_complex |  | signal_partial_fraction.invresz_complex |
| scifort_signal_partial_fraction_bridge | invresz_real_direct |  |  | scifort_signal_partial_fraction_invresz_real_direct |  | signal_partial_fraction.invresz_real_direct |
| scifort_signal_partial_fraction_bridge | residue_complex |  |  | scifort_signal_partial_fraction_residue_complex |  | signal_partial_fraction.residue_complex |
| scifort_signal_partial_fraction_bridge | residue_real |  |  | scifort_signal_partial_fraction_residue_real |  | signal_partial_fraction.residue_real |
| scifort_signal_partial_fraction_bridge | residuez_complex |  |  | scifort_signal_partial_fraction_residuez_complex |  | signal_partial_fraction.residuez_complex |
| scifort_signal_partial_fraction_bridge | residuez_real |  |  | scifort_signal_partial_fraction_residuez_real |  | signal_partial_fraction.residuez_real |
| scifort_signal_peaks_bridge | find_peaks |  |  | scifort_signal_peaks_find_peaks |  | signal_peaks.find_peaks |
| scifort_signal_peaks_bridge | peak_prominences |  |  | scifort_signal_peaks_peak_prominences |  | signal_peaks.peak_prominences |
| scifort_signal_peaks_bridge | peak_widths |  |  | scifort_signal_peaks_peak_widths |  | signal_peaks.peak_widths |
| scifort_signal_periodic_bridge | sawtooth_array |  |  | scifort_signal_periodic_sawtooth_array |  | signal_periodic.sawtooth_array |
| scifort_signal_periodic_bridge | sawtooth_scalar |  |  | scifort_signal_periodic_sawtooth_scalar |  | signal_periodic.sawtooth_scalar |
| scifort_signal_periodic_bridge | square_array |  |  | scifort_signal_periodic_square_array |  | signal_periodic.square_array |
| scifort_signal_periodic_bridge | square_scalar |  |  | scifort_signal_periodic_square_scalar |  | signal_periodic.square_scalar |
| scifort_signal_periodic_bridge | unit_impulse_1d |  |  | scifort_signal_periodic_unit_impulse_1d |  | signal_periodic.unit_impulse_1d |
| scifort_signal_periodic_bridge | unit_impulse_2d |  |  | scifort_signal_periodic_unit_impulse_2d |  | signal_periodic.unit_impulse_2d |
| scifort_signal_place_poles_bridge | place_poles_complex |  |  | scifort_signal_place_poles_place_poles_complex |  | signal_place_poles.place_poles_complex |
| scifort_signal_place_poles_bridge | place_poles_real |  |  | scifort_signal_place_poles_place_poles_real |  | signal_place_poles.place_poles_real |
| scifort_signal_place_poles_mimo_bridge | place_poles_mimo_nullspace |  |  | scifort_signal_poles_mimo_nullspace |  | signal_place_poles_mimo.place_poles_mimo_nullspace |
| scifort_signal_polynomial_bridge | savgol_coeffs |  |  | scifort_signal_polynomial_savgol_coeffs |  | signal_polynomial.savgol_coeffs |
| scifort_signal_polynomial_bridge | savgol_filter_complex_1d |  |  | scifort_signal_polynomial_savgol_filter_complex_1d |  | signal_polynomial.savgol_filter_complex_1d |
| scifort_signal_polynomial_bridge | savgol_filter_complex_2d |  |  | scifort_signal_polynomial_savgol_filter_complex_2d |  | signal_polynomial.savgol_filter_complex_2d |
| scifort_signal_polynomial_bridge | savgol_filter_complex_3d |  |  | scifort_signal_polynomial_savgol_filter_complex_3d |  | signal_polynomial.savgol_filter_complex_3d |
| scifort_signal_polynomial_bridge | savgol_filter_complex_4d |  |  | scifort_signal_polynomial_savgol_filter_complex_4d |  | signal_polynomial.savgol_filter_complex_4d |
| scifort_signal_polynomial_bridge | savgol_filter_nd_complex |  |  | scifort_signal_polynomial_savgol_filter_nd_complex |  | signal_polynomial.savgol_filter_nd_complex |
| scifort_signal_polynomial_bridge | savgol_filter_nd_real |  |  | scifort_signal_polynomial_savgol_filter_nd_real |  | signal_polynomial.savgol_filter_nd_real |
| scifort_signal_polynomial_bridge | savgol_filter_real_1d |  |  | scifort_signal_polynomial_savgol_filter_real_1d |  | signal_polynomial.savgol_filter_real_1d |
| scifort_signal_polynomial_bridge | savgol_filter_real_2d |  |  | scifort_signal_polynomial_savgol_filter_real_2d |  | signal_polynomial.savgol_filter_real_2d |
| scifort_signal_polynomial_bridge | savgol_filter_real_3d |  |  | scifort_signal_polynomial_savgol_filter_real_3d |  | signal_polynomial.savgol_filter_real_3d |
| scifort_signal_polynomial_bridge | savgol_filter_real_4d |  |  | scifort_signal_polynomial_savgol_filter_real_4d |  | signal_polynomial.savgol_filter_real_4d |
| scifort_signal_polynomial_bridge | savgol_irregular_complex |  |  | scifort_signal_polynomial_savgol_irregular_complex |  | signal_polynomial.savgol_irregular_complex |
| scifort_signal_polynomial_bridge | savgol_irregular_real |  |  | scifort_signal_polynomial_savgol_irregular_real |  | signal_polynomial.savgol_irregular_real |
| scifort_signal_rate_nd_bridge | decimate_into_complex |  |  | scifort_signal_rate_nd_decimate_into_complex |  | signal_rate_nd.decimate_into_complex |
| scifort_signal_rate_nd_bridge | decimate_into_complex_sos |  |  | scifort_signal_rate_nd_decimate_into_complex_sos |  | signal_rate_nd.decimate_into_complex_sos |
| scifort_signal_rate_nd_bridge | decimate_into_real |  |  | scifort_signal_rate_nd_decimate_into_real |  | signal_rate_nd.decimate_into_real |
| scifort_signal_rate_nd_bridge | decimate_into_real_complex_sos |  |  | scifort_signal_rate_nd_decimate_into_real_complex_sos |  | signal_rate_nd.decimate_into_real_complex_sos |
| scifort_signal_rate_nd_bridge | decimate_into_real_complex_tf |  |  | scifort_signal_rate_nd_decimate_into_real_complex_tf |  | signal_rate_nd.decimate_into_real_complex_tf |
| scifort_signal_rate_nd_bridge | poly_into_cc |  |  | scifort_signal_rate_nd_poly_into_cc |  | signal_rate_nd.poly_into_cc |
| scifort_signal_rate_nd_bridge | poly_into_cr |  |  | scifort_signal_rate_nd_poly_into_cr |  | signal_rate_nd.poly_into_cr |
| scifort_signal_rate_nd_bridge | poly_into_rc |  |  | scifort_signal_rate_nd_poly_into_rc |  | signal_rate_nd.poly_into_rc |
| scifort_signal_rate_nd_bridge | poly_into_rr |  |  | scifort_signal_rate_nd_poly_into_rr |  | signal_rate_nd.poly_into_rr |
| scifort_signal_rate_nd_bridge | resample_into_complex |  |  | scifort_signal_rate_nd_resample_into_complex |  | signal_rate_nd.resample_into_complex |
| scifort_signal_rate_nd_bridge | resample_into_real |  |  | scifort_signal_rate_nd_resample_into_real |  | signal_rate_nd.resample_into_real |
| scifort_signal_rate_nd_bridge | upfirdn_into_cc |  |  | scifort_signal_rate_nd_upfirdn_into_cc |  | signal_rate_nd.upfirdn_into_cc |
| scifort_signal_rate_nd_bridge | upfirdn_into_cr |  |  | scifort_signal_rate_nd_upfirdn_into_cr |  | signal_rate_nd.upfirdn_into_cr |
| scifort_signal_rate_nd_bridge | upfirdn_into_rc |  |  | scifort_signal_rate_nd_upfirdn_into_rc |  | signal_rate_nd.upfirdn_into_rc |
| scifort_signal_rate_nd_bridge | upfirdn_into_rr |  |  | scifort_signal_rate_nd_upfirdn_into_rr |  | signal_rate_nd.upfirdn_into_rr |
| scifort_signal_relative_extrema_bridge | argrelextrema |  |  | scifort_signal_relative_extrema_argrelextrema |  | signal_relative_extrema.argrelextrema |
| scifort_signal_relative_extrema_bridge | argrelextrema_mask_into |  |  | scifort_signal_relative_extrema_argrelextrema_mask_into |  | signal_relative_extrema.argrelextrema_mask_into |
| scifort_signal_relative_extrema_bridge | argrelmax |  |  | scifort_signal_relative_extrema_argrelmax |  | signal_relative_extrema.argrelmax |
| scifort_signal_relative_extrema_bridge | argrelmax_mask_into |  |  | scifort_signal_relative_extrema_argrelmax_mask_into |  | signal_relative_extrema.argrelmax_mask_into |
| scifort_signal_relative_extrema_bridge | argrelmin |  |  | scifort_signal_relative_extrema_argrelmin |  | signal_relative_extrema.argrelmin |
| scifort_signal_relative_extrema_bridge | argrelmin_mask_into |  |  | scifort_signal_relative_extrema_argrelmin_mask_into |  | signal_relative_extrema.argrelmin_mask_into |
| scifort_signal_remez_bridge | remez |  |  | scifort_signal_remez_remez |  | signal_remez.remez |
| scifort_signal_short_time_fft_bridge | create |  |  | scifort_signal_short_time_fft_create |  | signal_short_time_fft.create |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_complex |  | signal_short_time_fft.cross_spectrogram_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_complex_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_complex_real |  | signal_short_time_fft.cross_spectrogram_complex_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd10_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd10_complex |  | signal_short_time_fft.cross_spectrogram_nd10_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd10_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd10_real |  | signal_short_time_fft.cross_spectrogram_nd10_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd11_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd11_complex |  | signal_short_time_fft.cross_spectrogram_nd11_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd11_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd11_real |  | signal_short_time_fft.cross_spectrogram_nd11_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd12_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd12_complex |  | signal_short_time_fft.cross_spectrogram_nd12_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd12_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd12_real |  | signal_short_time_fft.cross_spectrogram_nd12_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd13_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd13_complex |  | signal_short_time_fft.cross_spectrogram_nd13_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd13_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd13_real |  | signal_short_time_fft.cross_spectrogram_nd13_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd14_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd14_complex |  | signal_short_time_fft.cross_spectrogram_nd14_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd14_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd14_real |  | signal_short_time_fft.cross_spectrogram_nd14_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd2_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd2_complex |  | signal_short_time_fft.cross_spectrogram_nd2_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd2_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd2_real |  | signal_short_time_fft.cross_spectrogram_nd2_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd3_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd3_complex |  | signal_short_time_fft.cross_spectrogram_nd3_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd3_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd3_real |  | signal_short_time_fft.cross_spectrogram_nd3_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd4_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd4_complex |  | signal_short_time_fft.cross_spectrogram_nd4_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd4_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd4_real |  | signal_short_time_fft.cross_spectrogram_nd4_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd5_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd5_complex |  | signal_short_time_fft.cross_spectrogram_nd5_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd5_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd5_real |  | signal_short_time_fft.cross_spectrogram_nd5_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd6_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd6_complex |  | signal_short_time_fft.cross_spectrogram_nd6_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd6_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd6_real |  | signal_short_time_fft.cross_spectrogram_nd6_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd7_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd7_complex |  | signal_short_time_fft.cross_spectrogram_nd7_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd7_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd7_real |  | signal_short_time_fft.cross_spectrogram_nd7_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd8_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd8_complex |  | signal_short_time_fft.cross_spectrogram_nd8_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd8_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd8_real |  | signal_short_time_fft.cross_spectrogram_nd8_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd9_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd9_complex |  | signal_short_time_fft.cross_spectrogram_nd9_complex |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_nd9_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_nd9_real |  | signal_short_time_fft.cross_spectrogram_nd9_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_real |  |  | scifort_signal_short_time_fft_cross_spectrogram_real |  | signal_short_time_fft.cross_spectrogram_real |
| scifort_signal_short_time_fft_bridge | cross_spectrogram_real_complex |  |  | scifort_signal_short_time_fft_cross_spectrogram_real_complex |  | signal_short_time_fft.cross_spectrogram_real_complex |
| scifort_signal_short_time_fft_bridge | delta_f |  |  | scifort_signal_short_time_fft_delta_f |  | signal_short_time_fft.delta_f |
| scifort_signal_short_time_fft_bridge | delta_t |  |  | scifort_signal_short_time_fft_delta_t |  | signal_short_time_fft.delta_t |
| scifort_signal_short_time_fft_bridge | destroy |  |  | scifort_signal_short_time_fft_destroy |  | signal_short_time_fft.destroy |
| scifort_signal_short_time_fft_bridge | equal_dual_complex |  |  | scifort_signal_short_time_fft_equal_dual_complex |  | signal_short_time_fft.equal_dual_complex |
| scifort_signal_short_time_fft_bridge | equal_dual_real |  |  | scifort_signal_short_time_fft_equal_dual_real |  | signal_short_time_fft.equal_dual_real |
| scifort_signal_short_time_fft_bridge | extent |  |  | scifort_signal_short_time_fft_extent |  | signal_short_time_fft.extent |
| scifort_signal_short_time_fft_bridge | frequency_count |  |  | scifort_signal_short_time_fft_frequency_count |  | signal_short_time_fft.frequency_count |
| scifort_signal_short_time_fft_bridge | frequency_points |  |  | scifort_signal_short_time_fft_frequency_points |  | signal_short_time_fft.frequency_points |
| scifort_signal_short_time_fft_bridge | get_dual_win |  |  | scifort_signal_short_time_fft_get_dual_win |  | signal_short_time_fft.get_dual_win |
| scifort_signal_short_time_fft_bridge | get_fft_mode |  |  | scifort_signal_short_time_fft_get_fft_mode |  | signal_short_time_fft.get_fft_mode |
| scifort_signal_short_time_fft_bridge | get_fs |  |  | scifort_signal_short_time_fft_get_fs |  | signal_short_time_fft.get_fs |
| scifort_signal_short_time_fft_bridge | get_hop |  |  | scifort_signal_short_time_fft_get_hop |  | signal_short_time_fft.get_hop |
| scifort_signal_short_time_fft_bridge | get_mfft |  |  | scifort_signal_short_time_fft_get_mfft |  | signal_short_time_fft.get_mfft |
| scifort_signal_short_time_fft_bridge | get_p_min |  |  | scifort_signal_short_time_fft_get_p_min |  | signal_short_time_fft.get_p_min |
| scifort_signal_short_time_fft_bridge | get_phase_shift |  |  | scifort_signal_short_time_fft_get_phase_shift |  | signal_short_time_fft.get_phase_shift |
| scifort_signal_short_time_fft_bridge | get_scaling |  |  | scifort_signal_short_time_fft_get_scaling |  | signal_short_time_fft.get_scaling |
| scifort_signal_short_time_fft_bridge | get_status |  |  | scifort_signal_short_time_fft_get_status |  | signal_short_time_fft.get_status |
| scifort_signal_short_time_fft_bridge | get_win |  |  | scifort_signal_short_time_fft_get_win |  | signal_short_time_fft.get_win |
| scifort_signal_short_time_fft_bridge | initialize_complex |  |  | scifort_signal_short_time_fft_initialize_complex |  | signal_short_time_fft.initialize_complex |
| scifort_signal_short_time_fft_bridge | initialize_from_dual_complex |  |  | scifort_signal_short_time_fft_initialize_from_dual_complex |  | signal_short_time_fft.initialize_from_dual_complex |
| scifort_signal_short_time_fft_bridge | initialize_from_dual_real |  |  | scifort_signal_short_time_fft_initialize_from_dual_real |  | signal_short_time_fft.initialize_from_dual_real |
| scifort_signal_short_time_fft_bridge | initialize_real |  |  | scifort_signal_short_time_fft_initialize_real |  | signal_short_time_fft.initialize_real |
| scifort_signal_short_time_fft_bridge | initialize_window |  |  | scifort_signal_short_time_fft_initialize_window |  | signal_short_time_fft.initialize_window |
| scifort_signal_short_time_fft_bridge | invertible |  |  | scifort_signal_short_time_fft_invertible |  | signal_short_time_fft.invertible |
| scifort_signal_short_time_fft_bridge | istft_complex |  |  | scifort_signal_short_time_fft_istft_complex |  | signal_short_time_fft.istft_complex |
| scifort_signal_short_time_fft_bridge | istft_nd10_complex |  |  | scifort_signal_short_time_fft_istft_nd10_complex |  | signal_short_time_fft.istft_nd10_complex |
| scifort_signal_short_time_fft_bridge | istft_nd10_real |  |  | scifort_signal_short_time_fft_istft_nd10_real |  | signal_short_time_fft.istft_nd10_real |
| scifort_signal_short_time_fft_bridge | istft_nd11_complex |  |  | scifort_signal_short_time_fft_istft_nd11_complex |  | signal_short_time_fft.istft_nd11_complex |
| scifort_signal_short_time_fft_bridge | istft_nd11_real |  |  | scifort_signal_short_time_fft_istft_nd11_real |  | signal_short_time_fft.istft_nd11_real |
| scifort_signal_short_time_fft_bridge | istft_nd12_complex |  |  | scifort_signal_short_time_fft_istft_nd12_complex |  | signal_short_time_fft.istft_nd12_complex |
| scifort_signal_short_time_fft_bridge | istft_nd12_real |  |  | scifort_signal_short_time_fft_istft_nd12_real |  | signal_short_time_fft.istft_nd12_real |
| scifort_signal_short_time_fft_bridge | istft_nd13_complex |  |  | scifort_signal_short_time_fft_istft_nd13_complex |  | signal_short_time_fft.istft_nd13_complex |
| scifort_signal_short_time_fft_bridge | istft_nd13_real |  |  | scifort_signal_short_time_fft_istft_nd13_real |  | signal_short_time_fft.istft_nd13_real |
| scifort_signal_short_time_fft_bridge | istft_nd14_complex |  |  | scifort_signal_short_time_fft_istft_nd14_complex |  | signal_short_time_fft.istft_nd14_complex |
| scifort_signal_short_time_fft_bridge | istft_nd14_real |  |  | scifort_signal_short_time_fft_istft_nd14_real |  | signal_short_time_fft.istft_nd14_real |
| scifort_signal_short_time_fft_bridge | istft_nd15_complex |  |  | scifort_signal_short_time_fft_istft_nd15_complex |  | signal_short_time_fft.istft_nd15_complex |
| scifort_signal_short_time_fft_bridge | istft_nd15_real |  |  | scifort_signal_short_time_fft_istft_nd15_real |  | signal_short_time_fft.istft_nd15_real |
| scifort_signal_short_time_fft_bridge | istft_nd3_complex |  |  | scifort_signal_short_time_fft_istft_nd3_complex |  | signal_short_time_fft.istft_nd3_complex |
| scifort_signal_short_time_fft_bridge | istft_nd3_real |  |  | scifort_signal_short_time_fft_istft_nd3_real |  | signal_short_time_fft.istft_nd3_real |
| scifort_signal_short_time_fft_bridge | istft_nd4_complex |  |  | scifort_signal_short_time_fft_istft_nd4_complex |  | signal_short_time_fft.istft_nd4_complex |
| scifort_signal_short_time_fft_bridge | istft_nd4_real |  |  | scifort_signal_short_time_fft_istft_nd4_real |  | signal_short_time_fft.istft_nd4_real |
| scifort_signal_short_time_fft_bridge | istft_nd5_complex |  |  | scifort_signal_short_time_fft_istft_nd5_complex |  | signal_short_time_fft.istft_nd5_complex |
| scifort_signal_short_time_fft_bridge | istft_nd5_real |  |  | scifort_signal_short_time_fft_istft_nd5_real |  | signal_short_time_fft.istft_nd5_real |
| scifort_signal_short_time_fft_bridge | istft_nd6_complex |  |  | scifort_signal_short_time_fft_istft_nd6_complex |  | signal_short_time_fft.istft_nd6_complex |
| scifort_signal_short_time_fft_bridge | istft_nd6_real |  |  | scifort_signal_short_time_fft_istft_nd6_real |  | signal_short_time_fft.istft_nd6_real |
| scifort_signal_short_time_fft_bridge | istft_nd7_complex |  |  | scifort_signal_short_time_fft_istft_nd7_complex |  | signal_short_time_fft.istft_nd7_complex |
| scifort_signal_short_time_fft_bridge | istft_nd7_real |  |  | scifort_signal_short_time_fft_istft_nd7_real |  | signal_short_time_fft.istft_nd7_real |
| scifort_signal_short_time_fft_bridge | istft_nd8_complex |  |  | scifort_signal_short_time_fft_istft_nd8_complex |  | signal_short_time_fft.istft_nd8_complex |
| scifort_signal_short_time_fft_bridge | istft_nd8_real |  |  | scifort_signal_short_time_fft_istft_nd8_real |  | signal_short_time_fft.istft_nd8_real |
| scifort_signal_short_time_fft_bridge | istft_nd9_complex |  |  | scifort_signal_short_time_fft_istft_nd9_complex |  | signal_short_time_fft.istft_nd9_complex |
| scifort_signal_short_time_fft_bridge | istft_nd9_real |  |  | scifort_signal_short_time_fft_istft_nd9_real |  | signal_short_time_fft.istft_nd9_real |
| scifort_signal_short_time_fft_bridge | istft_real |  |  | scifort_signal_short_time_fft_istft_real |  | signal_short_time_fft.istft_real |
| scifort_signal_short_time_fft_bridge | k_max |  |  | scifort_signal_short_time_fft_k_max |  | signal_short_time_fft.k_max |
| scifort_signal_short_time_fft_bridge | k_min |  |  | scifort_signal_short_time_fft_k_min |  | signal_short_time_fft.k_min |
| scifort_signal_short_time_fft_bridge | lower_border_end |  |  | scifort_signal_short_time_fft_lower_border_end |  | signal_short_time_fft.lower_border_end |
| scifort_signal_short_time_fft_bridge | nearest_k_p |  |  | scifort_signal_short_time_fft_nearest_k_p |  | signal_short_time_fft.nearest_k_p |
| scifort_signal_short_time_fft_bridge | p_max |  |  | scifort_signal_short_time_fft_p_max |  | signal_short_time_fft.p_max |
| scifort_signal_short_time_fft_bridge | p_num |  |  | scifort_signal_short_time_fft_p_num |  | signal_short_time_fft.p_num |
| scifort_signal_short_time_fft_bridge | p_range |  |  | scifort_signal_short_time_fft_p_range |  | signal_short_time_fft.p_range |
| scifort_signal_short_time_fft_bridge | spectrogram_complex |  |  | scifort_signal_short_time_fft_spectrogram_complex |  | signal_short_time_fft.spectrogram_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd10_complex |  |  | scifort_signal_short_time_fft_spectrogram_nd10_complex |  | signal_short_time_fft.spectrogram_nd10_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd10_real |  |  | scifort_signal_short_time_fft_spectrogram_nd10_real |  | signal_short_time_fft.spectrogram_nd10_real |
| scifort_signal_short_time_fft_bridge | spectrogram_nd11_complex |  |  | scifort_signal_short_time_fft_spectrogram_nd11_complex |  | signal_short_time_fft.spectrogram_nd11_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd11_real |  |  | scifort_signal_short_time_fft_spectrogram_nd11_real |  | signal_short_time_fft.spectrogram_nd11_real |
| scifort_signal_short_time_fft_bridge | spectrogram_nd12_complex |  |  | scifort_signal_short_time_fft_spectrogram_nd12_complex |  | signal_short_time_fft.spectrogram_nd12_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd12_real |  |  | scifort_signal_short_time_fft_spectrogram_nd12_real |  | signal_short_time_fft.spectrogram_nd12_real |
| scifort_signal_short_time_fft_bridge | spectrogram_nd13_complex |  |  | scifort_signal_short_time_fft_spectrogram_nd13_complex |  | signal_short_time_fft.spectrogram_nd13_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd13_real |  |  | scifort_signal_short_time_fft_spectrogram_nd13_real |  | signal_short_time_fft.spectrogram_nd13_real |
| scifort_signal_short_time_fft_bridge | spectrogram_nd14_complex |  |  | scifort_signal_short_time_fft_spectrogram_nd14_complex |  | signal_short_time_fft.spectrogram_nd14_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd14_real |  |  | scifort_signal_short_time_fft_spectrogram_nd14_real |  | signal_short_time_fft.spectrogram_nd14_real |
| scifort_signal_short_time_fft_bridge | spectrogram_nd2_complex |  |  | scifort_signal_short_time_fft_spectrogram_nd2_complex |  | signal_short_time_fft.spectrogram_nd2_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd2_real |  |  | scifort_signal_short_time_fft_spectrogram_nd2_real |  | signal_short_time_fft.spectrogram_nd2_real |
| scifort_signal_short_time_fft_bridge | spectrogram_nd3_complex |  |  | scifort_signal_short_time_fft_spectrogram_nd3_complex |  | signal_short_time_fft.spectrogram_nd3_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd3_real |  |  | scifort_signal_short_time_fft_spectrogram_nd3_real |  | signal_short_time_fft.spectrogram_nd3_real |
| scifort_signal_short_time_fft_bridge | spectrogram_nd4_complex |  |  | scifort_signal_short_time_fft_spectrogram_nd4_complex |  | signal_short_time_fft.spectrogram_nd4_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd4_real |  |  | scifort_signal_short_time_fft_spectrogram_nd4_real |  | signal_short_time_fft.spectrogram_nd4_real |
| scifort_signal_short_time_fft_bridge | spectrogram_nd5_complex |  |  | scifort_signal_short_time_fft_spectrogram_nd5_complex |  | signal_short_time_fft.spectrogram_nd5_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd5_real |  |  | scifort_signal_short_time_fft_spectrogram_nd5_real |  | signal_short_time_fft.spectrogram_nd5_real |
| scifort_signal_short_time_fft_bridge | spectrogram_nd6_complex |  |  | scifort_signal_short_time_fft_spectrogram_nd6_complex |  | signal_short_time_fft.spectrogram_nd6_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd6_real |  |  | scifort_signal_short_time_fft_spectrogram_nd6_real |  | signal_short_time_fft.spectrogram_nd6_real |
| scifort_signal_short_time_fft_bridge | spectrogram_nd7_complex |  |  | scifort_signal_short_time_fft_spectrogram_nd7_complex |  | signal_short_time_fft.spectrogram_nd7_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd7_real |  |  | scifort_signal_short_time_fft_spectrogram_nd7_real |  | signal_short_time_fft.spectrogram_nd7_real |
| scifort_signal_short_time_fft_bridge | spectrogram_nd8_complex |  |  | scifort_signal_short_time_fft_spectrogram_nd8_complex |  | signal_short_time_fft.spectrogram_nd8_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd8_real |  |  | scifort_signal_short_time_fft_spectrogram_nd8_real |  | signal_short_time_fft.spectrogram_nd8_real |
| scifort_signal_short_time_fft_bridge | spectrogram_nd9_complex |  |  | scifort_signal_short_time_fft_spectrogram_nd9_complex |  | signal_short_time_fft.spectrogram_nd9_complex |
| scifort_signal_short_time_fft_bridge | spectrogram_nd9_real |  |  | scifort_signal_short_time_fft_spectrogram_nd9_real |  | signal_short_time_fft.spectrogram_nd9_real |
| scifort_signal_short_time_fft_bridge | spectrogram_real |  |  | scifort_signal_short_time_fft_spectrogram_real |  | signal_short_time_fft.spectrogram_real |
| scifort_signal_short_time_fft_bridge | stft_complex |  |  | scifort_signal_short_time_fft_stft_complex |  | signal_short_time_fft.stft_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_callable_complex |  |  | scifort_signal_short_time_fft_stft_detrend_callable_complex |  | signal_short_time_fft.stft_detrend_callable_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_callable_nd2_complex |  |  | scifort_signal_short_time_fft_stft_detrend_callable_nd2_complex |  | signal_short_time_fft.stft_detrend_callable_nd2_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_callable_nd2_real |  |  | scifort_signal_short_time_fft_stft_detrend_callable_nd2_real |  | signal_short_time_fft.stft_detrend_callable_nd2_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_callable_nd3_complex |  |  | scifort_signal_short_time_fft_stft_detrend_callable_nd3_complex |  | signal_short_time_fft.stft_detrend_callable_nd3_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_callable_nd3_real |  |  | scifort_signal_short_time_fft_stft_detrend_callable_nd3_real |  | signal_short_time_fft.stft_detrend_callable_nd3_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_callable_real |  |  | scifort_signal_short_time_fft_stft_detrend_callable_real |  | signal_short_time_fft.stft_detrend_callable_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_complex |  |  | scifort_signal_short_time_fft_stft_detrend_complex |  | signal_short_time_fft.stft_detrend_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd10_complex |  |  | scifort_signal_short_time_fft_stft_detrend_nd10_complex |  | signal_short_time_fft.stft_detrend_nd10_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd10_real |  |  | scifort_signal_short_time_fft_stft_detrend_nd10_real |  | signal_short_time_fft.stft_detrend_nd10_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd11_complex |  |  | scifort_signal_short_time_fft_stft_detrend_nd11_complex |  | signal_short_time_fft.stft_detrend_nd11_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd11_real |  |  | scifort_signal_short_time_fft_stft_detrend_nd11_real |  | signal_short_time_fft.stft_detrend_nd11_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd12_complex |  |  | scifort_signal_short_time_fft_stft_detrend_nd12_complex |  | signal_short_time_fft.stft_detrend_nd12_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd12_real |  |  | scifort_signal_short_time_fft_stft_detrend_nd12_real |  | signal_short_time_fft.stft_detrend_nd12_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd13_complex |  |  | scifort_signal_short_time_fft_stft_detrend_nd13_complex |  | signal_short_time_fft.stft_detrend_nd13_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd13_real |  |  | scifort_signal_short_time_fft_stft_detrend_nd13_real |  | signal_short_time_fft.stft_detrend_nd13_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd14_complex |  |  | scifort_signal_short_time_fft_stft_detrend_nd14_complex |  | signal_short_time_fft.stft_detrend_nd14_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd14_real |  |  | scifort_signal_short_time_fft_stft_detrend_nd14_real |  | signal_short_time_fft.stft_detrend_nd14_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd2_complex |  |  | scifort_signal_short_time_fft_stft_detrend_nd2_complex |  | signal_short_time_fft.stft_detrend_nd2_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd2_real |  |  | scifort_signal_short_time_fft_stft_detrend_nd2_real |  | signal_short_time_fft.stft_detrend_nd2_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd3_complex |  |  | scifort_signal_short_time_fft_stft_detrend_nd3_complex |  | signal_short_time_fft.stft_detrend_nd3_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd3_real |  |  | scifort_signal_short_time_fft_stft_detrend_nd3_real |  | signal_short_time_fft.stft_detrend_nd3_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd4_complex |  |  | scifort_signal_short_time_fft_stft_detrend_nd4_complex |  | signal_short_time_fft.stft_detrend_nd4_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd4_real |  |  | scifort_signal_short_time_fft_stft_detrend_nd4_real |  | signal_short_time_fft.stft_detrend_nd4_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd5_complex |  |  | scifort_signal_short_time_fft_stft_detrend_nd5_complex |  | signal_short_time_fft.stft_detrend_nd5_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd5_real |  |  | scifort_signal_short_time_fft_stft_detrend_nd5_real |  | signal_short_time_fft.stft_detrend_nd5_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd6_complex |  |  | scifort_signal_short_time_fft_stft_detrend_nd6_complex |  | signal_short_time_fft.stft_detrend_nd6_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd6_real |  |  | scifort_signal_short_time_fft_stft_detrend_nd6_real |  | signal_short_time_fft.stft_detrend_nd6_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd7_complex |  |  | scifort_signal_short_time_fft_stft_detrend_nd7_complex |  | signal_short_time_fft.stft_detrend_nd7_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd7_real |  |  | scifort_signal_short_time_fft_stft_detrend_nd7_real |  | signal_short_time_fft.stft_detrend_nd7_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd8_complex |  |  | scifort_signal_short_time_fft_stft_detrend_nd8_complex |  | signal_short_time_fft.stft_detrend_nd8_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd8_real |  |  | scifort_signal_short_time_fft_stft_detrend_nd8_real |  | signal_short_time_fft.stft_detrend_nd8_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd9_complex |  |  | scifort_signal_short_time_fft_stft_detrend_nd9_complex |  | signal_short_time_fft.stft_detrend_nd9_complex |
| scifort_signal_short_time_fft_bridge | stft_detrend_nd9_real |  |  | scifort_signal_short_time_fft_stft_detrend_nd9_real |  | signal_short_time_fft.stft_detrend_nd9_real |
| scifort_signal_short_time_fft_bridge | stft_detrend_real |  |  | scifort_signal_short_time_fft_stft_detrend_real |  | signal_short_time_fft.stft_detrend_real |
| scifort_signal_short_time_fft_bridge | stft_nd10_complex |  |  | scifort_signal_short_time_fft_stft_nd10_complex |  | signal_short_time_fft.stft_nd10_complex |
| scifort_signal_short_time_fft_bridge | stft_nd10_real |  |  | scifort_signal_short_time_fft_stft_nd10_real |  | signal_short_time_fft.stft_nd10_real |
| scifort_signal_short_time_fft_bridge | stft_nd11_complex |  |  | scifort_signal_short_time_fft_stft_nd11_complex |  | signal_short_time_fft.stft_nd11_complex |
| scifort_signal_short_time_fft_bridge | stft_nd11_real |  |  | scifort_signal_short_time_fft_stft_nd11_real |  | signal_short_time_fft.stft_nd11_real |
| scifort_signal_short_time_fft_bridge | stft_nd12_complex |  |  | scifort_signal_short_time_fft_stft_nd12_complex |  | signal_short_time_fft.stft_nd12_complex |
| scifort_signal_short_time_fft_bridge | stft_nd12_real |  |  | scifort_signal_short_time_fft_stft_nd12_real |  | signal_short_time_fft.stft_nd12_real |
| scifort_signal_short_time_fft_bridge | stft_nd13_complex |  |  | scifort_signal_short_time_fft_stft_nd13_complex |  | signal_short_time_fft.stft_nd13_complex |
| scifort_signal_short_time_fft_bridge | stft_nd13_real |  |  | scifort_signal_short_time_fft_stft_nd13_real |  | signal_short_time_fft.stft_nd13_real |
| scifort_signal_short_time_fft_bridge | stft_nd14_complex |  |  | scifort_signal_short_time_fft_stft_nd14_complex |  | signal_short_time_fft.stft_nd14_complex |
| scifort_signal_short_time_fft_bridge | stft_nd14_real |  |  | scifort_signal_short_time_fft_stft_nd14_real |  | signal_short_time_fft.stft_nd14_real |
| scifort_signal_short_time_fft_bridge | stft_nd2_complex |  |  | scifort_signal_short_time_fft_stft_nd2_complex |  | signal_short_time_fft.stft_nd2_complex |
| scifort_signal_short_time_fft_bridge | stft_nd2_real |  |  | scifort_signal_short_time_fft_stft_nd2_real |  | signal_short_time_fft.stft_nd2_real |
| scifort_signal_short_time_fft_bridge | stft_nd3_complex |  |  | scifort_signal_short_time_fft_stft_nd3_complex |  | signal_short_time_fft.stft_nd3_complex |
| scifort_signal_short_time_fft_bridge | stft_nd3_real |  |  | scifort_signal_short_time_fft_stft_nd3_real |  | signal_short_time_fft.stft_nd3_real |
| scifort_signal_short_time_fft_bridge | stft_nd4_complex |  |  | scifort_signal_short_time_fft_stft_nd4_complex |  | signal_short_time_fft.stft_nd4_complex |
| scifort_signal_short_time_fft_bridge | stft_nd4_real |  |  | scifort_signal_short_time_fft_stft_nd4_real |  | signal_short_time_fft.stft_nd4_real |
| scifort_signal_short_time_fft_bridge | stft_nd5_complex |  |  | scifort_signal_short_time_fft_stft_nd5_complex |  | signal_short_time_fft.stft_nd5_complex |
| scifort_signal_short_time_fft_bridge | stft_nd5_real |  |  | scifort_signal_short_time_fft_stft_nd5_real |  | signal_short_time_fft.stft_nd5_real |
| scifort_signal_short_time_fft_bridge | stft_nd6_complex |  |  | scifort_signal_short_time_fft_stft_nd6_complex |  | signal_short_time_fft.stft_nd6_complex |
| scifort_signal_short_time_fft_bridge | stft_nd6_real |  |  | scifort_signal_short_time_fft_stft_nd6_real |  | signal_short_time_fft.stft_nd6_real |
| scifort_signal_short_time_fft_bridge | stft_nd7_complex |  |  | scifort_signal_short_time_fft_stft_nd7_complex |  | signal_short_time_fft.stft_nd7_complex |
| scifort_signal_short_time_fft_bridge | stft_nd7_real |  |  | scifort_signal_short_time_fft_stft_nd7_real |  | signal_short_time_fft.stft_nd7_real |
| scifort_signal_short_time_fft_bridge | stft_nd8_complex |  |  | scifort_signal_short_time_fft_stft_nd8_complex |  | signal_short_time_fft.stft_nd8_complex |
| scifort_signal_short_time_fft_bridge | stft_nd8_real |  |  | scifort_signal_short_time_fft_stft_nd8_real |  | signal_short_time_fft.stft_nd8_real |
| scifort_signal_short_time_fft_bridge | stft_nd9_complex |  |  | scifort_signal_short_time_fft_stft_nd9_complex |  | signal_short_time_fft.stft_nd9_complex |
| scifort_signal_short_time_fft_bridge | stft_nd9_real |  |  | scifort_signal_short_time_fft_stft_nd9_real |  | signal_short_time_fft.stft_nd9_real |
| scifort_signal_short_time_fft_bridge | stft_real |  |  | scifort_signal_short_time_fft_stft_real |  | signal_short_time_fft.stft_real |
| scifort_signal_short_time_fft_bridge | time_points |  |  | scifort_signal_short_time_fft_time_points |  | signal_short_time_fft.time_points |
| scifort_signal_short_time_fft_bridge | upper_border_begin |  |  | scifort_signal_short_time_fft_upper_border_begin |  | signal_short_time_fft.upper_border_begin |
| scifort_signal_sos_filter_bridge | sosfilt_complex |  |  | scifort_signal_sos_filter_sosfilt_complex |  | signal_sos_filter.sosfilt_complex |
| scifort_signal_sos_filter_bridge | sosfilt_matrix_complex |  |  | scifort_signal_sos_filter_sosfilt_matrix_complex |  | signal_sos_filter.sosfilt_matrix_complex |
| scifort_signal_sos_filter_bridge | sosfilt_matrix_real |  |  | scifort_signal_sos_filter_sosfilt_matrix_real |  | signal_sos_filter.sosfilt_matrix_real |
| scifort_signal_sos_filter_bridge | sosfilt_nd_complex |  |  | scifort_signal_sos_filter_sosfilt_nd_complex |  | signal_sos_filter.sosfilt_nd_complex |
| scifort_signal_sos_filter_bridge | sosfilt_nd_complex_sos_real_input |  |  | scifort_signal_sos_filter_sosfilt_nd_complex_sos_real_input |  | signal_sos_filter.sosfilt_nd_complex_sos_real_input |
| scifort_signal_sos_filter_bridge | sosfilt_nd_real |  |  | scifort_signal_sos_filter_sosfilt_nd_real |  | signal_sos_filter.sosfilt_nd_real |
| scifort_signal_sos_filter_bridge | sosfilt_nd_real_sos_complex_input |  |  | scifort_signal_sos_filter_sosfilt_nd_real_sos_complex_input |  | signal_sos_filter.sosfilt_nd_real_sos_complex_input |
| scifort_signal_sos_filter_bridge | sosfilt_rank3_complex |  |  | scifort_signal_sos_filter_sosfilt_rank3_complex |  | signal_sos_filter.sosfilt_rank3_complex |
| scifort_signal_sos_filter_bridge | sosfilt_rank3_real |  |  | scifort_signal_sos_filter_sosfilt_rank3_real |  | signal_sos_filter.sosfilt_rank3_real |
| scifort_signal_sos_filter_bridge | sosfilt_real |  |  | scifort_signal_sos_filter_sosfilt_real |  | signal_sos_filter.sosfilt_real |
| scifort_signal_sos_filter_bridge | sosfilt_zi_complex |  |  | scifort_signal_sos_filter_sosfilt_zi_complex |  | signal_sos_filter.sosfilt_zi_complex |
| scifort_signal_sos_filter_bridge | sosfilt_zi_real |  |  | scifort_signal_sos_filter_sosfilt_zi_real |  | signal_sos_filter.sosfilt_zi_real |
| scifort_signal_spatial_bridge | order_int_int_1d |  |  | scifort_signal_spatial_order_int_int_1d |  | signal_spatial.order_int_int_1d |
| scifort_signal_spatial_bridge | order_int_int_2d |  |  | scifort_signal_spatial_order_int_int_2d |  | signal_spatial.order_int_int_2d |
| scifort_signal_spatial_bridge | order_int_int_3d |  |  | scifort_signal_spatial_order_int_int_3d |  | signal_spatial.order_int_int_3d |
| scifort_signal_spatial_bridge | order_int_logical_1d |  |  | scifort_signal_spatial_order_int_logical_1d |  | signal_spatial.order_int_logical_1d |
| scifort_signal_spatial_bridge | order_int_logical_2d |  |  | scifort_signal_spatial_order_int_logical_2d |  | signal_spatial.order_int_logical_2d |
| scifort_signal_spatial_bridge | order_int_logical_3d |  |  | scifort_signal_spatial_order_int_logical_3d |  | signal_spatial.order_int_logical_3d |
| scifort_signal_spatial_bridge | order_int_real_1d |  |  | scifort_signal_spatial_order_int_real_1d |  | signal_spatial.order_int_real_1d |
| scifort_signal_spatial_bridge | order_int_real_2d |  |  | scifort_signal_spatial_order_int_real_2d |  | signal_spatial.order_int_real_2d |
| scifort_signal_spatial_bridge | order_int_real_3d |  |  | scifort_signal_spatial_order_int_real_3d |  | signal_spatial.order_int_real_3d |
| scifort_signal_spatial_bridge | order_real_int_1d |  |  | scifort_signal_spatial_order_real_int_1d |  | signal_spatial.order_real_int_1d |
| scifort_signal_spatial_bridge | order_real_int_2d |  |  | scifort_signal_spatial_order_real_int_2d |  | signal_spatial.order_real_int_2d |
| scifort_signal_spatial_bridge | order_real_int_3d |  |  | scifort_signal_spatial_order_real_int_3d |  | signal_spatial.order_real_int_3d |
| scifort_signal_spatial_bridge | order_real_logical_1d |  |  | scifort_signal_spatial_order_real_logical_1d |  | signal_spatial.order_real_logical_1d |
| scifort_signal_spatial_bridge | order_real_logical_2d |  |  | scifort_signal_spatial_order_real_logical_2d |  | signal_spatial.order_real_logical_2d |
| scifort_signal_spatial_bridge | order_real_logical_3d |  |  | scifort_signal_spatial_order_real_logical_3d |  | signal_spatial.order_real_logical_3d |
| scifort_signal_spatial_bridge | order_real_real_1d |  |  | scifort_signal_spatial_order_real_real_1d |  | signal_spatial.order_real_real_1d |
| scifort_signal_spatial_bridge | order_real_real_2d |  |  | scifort_signal_spatial_order_real_real_2d |  | signal_spatial.order_real_real_2d |
| scifort_signal_spatial_bridge | order_real_real_3d |  |  | scifort_signal_spatial_order_real_real_3d |  | signal_spatial.order_real_real_3d |
| scifort_signal_spatial_bridge | sep_complex_complex_complex |  |  | scifort_signal_spatial_sep_complex_complex_complex |  | signal_spatial.sep_complex_complex_complex |
| scifort_signal_spatial_bridge | sep_complex_complex_real |  |  | scifort_signal_spatial_sep_complex_complex_real |  | signal_spatial.sep_complex_complex_real |
| scifort_signal_spatial_bridge | sep_complex_real_complex |  |  | scifort_signal_spatial_sep_complex_real_complex |  | signal_spatial.sep_complex_real_complex |
| scifort_signal_spatial_bridge | sep_complex_real_real |  |  | scifort_signal_spatial_sep_complex_real_real |  | signal_spatial.sep_complex_real_real |
| scifort_signal_spatial_bridge | sep_int_complex_complex |  |  | scifort_signal_spatial_sep_int_complex_complex |  | signal_spatial.sep_int_complex_complex |
| scifort_signal_spatial_bridge | sep_int_complex_real |  |  | scifort_signal_spatial_sep_int_complex_real |  | signal_spatial.sep_int_complex_real |
| scifort_signal_spatial_bridge | sep_int_real_complex |  |  | scifort_signal_spatial_sep_int_real_complex |  | signal_spatial.sep_int_real_complex |
| scifort_signal_spatial_bridge | sep_int_real_real |  |  | scifort_signal_spatial_sep_int_real_real |  | signal_spatial.sep_int_real_real |
| scifort_signal_spatial_bridge | sep_real_complex_complex |  |  | scifort_signal_spatial_sep_real_complex_complex |  | signal_spatial.sep_real_complex_complex |
| scifort_signal_spatial_bridge | sep_real_complex_real |  |  | scifort_signal_spatial_sep_real_complex_real |  | signal_spatial.sep_real_complex_real |
| scifort_signal_spatial_bridge | sep_real_real_complex |  |  | scifort_signal_spatial_sep_real_real_complex |  | signal_spatial.sep_real_real_complex |
| scifort_signal_spatial_bridge | sep_real_real_real |  |  | scifort_signal_spatial_sep_real_real_real |  | signal_spatial.sep_real_real_real |
| scifort_signal_spectral_complex_bridge | coherence_complex |  |  | scifort_signal_spectral_complex_coherence_complex |  | signal_spectral_complex.coherence_complex |
| scifort_signal_spectral_complex_bridge | coherence_complex_real |  |  | scifort_signal_spectral_complex_coherence_complex_real |  | signal_spectral_complex.coherence_complex_real |
| scifort_signal_spectral_complex_bridge | coherence_real_complex |  |  | scifort_signal_spectral_complex_coherence_real_complex |  | signal_spectral_complex.coherence_real_complex |
| scifort_signal_spectral_complex_bridge | csd_complex |  |  | scifort_signal_spectral_complex_csd_complex |  | signal_spectral_complex.csd_complex |
| scifort_signal_spectral_complex_bridge | csd_complex_real |  |  | scifort_signal_spectral_complex_csd_complex_real |  | signal_spectral_complex.csd_complex_real |
| scifort_signal_spectral_complex_bridge | csd_real_complex |  |  | scifort_signal_spectral_complex_csd_real_complex |  | signal_spectral_complex.csd_real_complex |
| scifort_signal_spectral_complex_bridge | periodogram_complex |  |  | scifort_signal_spectral_complex_periodogram_complex |  | signal_spectral_complex.periodogram_complex |
| scifort_signal_spectral_complex_bridge | spectrogram_complex |  |  | scifort_signal_spectral_complex_spectrogram_complex |  | signal_spectral_complex.spectrogram_complex |
| scifort_signal_spectral_complex_bridge | stft_complex |  |  | scifort_signal_spectral_complex_stft_complex |  | signal_spectral_complex.stft_complex |
| scifort_signal_spectral_complex_bridge | welch_complex |  |  | scifort_signal_spectral_complex_welch_complex |  | signal_spectral_complex.welch_complex |
| scifort_signal_spectral_nd_complex_bridge | coherence_cc |  |  | scifort_signal_spectral_nd_complex_coherence_cc |  | signal_spectral_nd_complex.coherence_cc |
| scifort_signal_spectral_nd_complex_bridge | coherence_cr |  |  | scifort_signal_spectral_nd_complex_coherence_cr |  | signal_spectral_nd_complex.coherence_cr |
| scifort_signal_spectral_nd_complex_bridge | coherence_rc |  |  | scifort_signal_spectral_nd_complex_coherence_rc |  | signal_spectral_nd_complex.coherence_rc |
| scifort_signal_spectral_nd_complex_bridge | csd_cc |  |  | scifort_signal_spectral_nd_complex_csd_cc |  | signal_spectral_nd_complex.csd_cc |
| scifort_signal_spectral_nd_complex_bridge | csd_cr |  |  | scifort_signal_spectral_nd_complex_csd_cr |  | signal_spectral_nd_complex.csd_cr |
| scifort_signal_spectral_nd_complex_bridge | csd_rc |  |  | scifort_signal_spectral_nd_complex_csd_rc |  | signal_spectral_nd_complex.csd_rc |
| scifort_signal_spectral_nd_complex_bridge | periodogram_complex |  |  | scifort_signal_spectral_nd_complex_periodogram_complex |  | signal_spectral_nd_complex.periodogram_complex |
| scifort_signal_spectral_nd_complex_bridge | welch_complex |  |  | scifort_signal_spectral_nd_complex_welch_complex |  | signal_spectral_nd_complex.welch_complex |
| scifort_signal_spectral_nd_real_bridge | coherence_rr |  |  | scifort_signal_spectral_nd_real_coherence_rr |  | signal_spectral_nd_real.coherence_rr |
| scifort_signal_spectral_nd_real_bridge | csd_rr |  |  | scifort_signal_spectral_nd_real_csd_rr |  | signal_spectral_nd_real.csd_rr |
| scifort_signal_spectral_nd_real_bridge | periodogram_real |  |  | scifort_signal_spectral_nd_real_periodogram_real |  | signal_spectral_nd_real.periodogram_real |
| scifort_signal_spectral_nd_real_bridge | welch_real |  |  | scifort_signal_spectral_nd_real_welch_real |  | signal_spectral_nd_real.welch_real |
| scifort_signal_spectral_real_bridge | coherence |  |  | scifort_signal_spectral_real_coherence |  | signal_spectral_real.coherence |
| scifort_signal_spectral_real_bridge | csd |  |  | scifort_signal_spectral_real_csd |  | signal_spectral_real.csd |
| scifort_signal_spectral_real_bridge | periodogram |  |  | scifort_signal_spectral_real_periodogram |  | signal_spectral_real.periodogram |
| scifort_signal_spectral_real_bridge | spectrogram |  |  | scifort_signal_spectral_real_spectrogram |  | signal_spectral_real.spectrogram |
| scifort_signal_spectral_real_bridge | stft |  |  | scifort_signal_spectral_real_stft |  | signal_spectral_real.stft |
| scifort_signal_spectral_real_bridge | welch |  |  | scifort_signal_spectral_real_welch |  | signal_spectral_real.welch |
| scifort_signal_spline2d_bridge | cspline2d_complex |  |  | scifort_signal_spline2d_cspline2d_complex |  | signal_spline2d.cspline2d_complex |
| scifort_signal_spline2d_bridge | cspline2d_real |  |  | scifort_signal_spline2d_cspline2d_real |  | signal_spline2d.cspline2d_real |
| scifort_signal_spline2d_bridge | qspline2d_complex |  |  | scifort_signal_spline2d_qspline2d_complex |  | signal_spline2d.qspline2d_complex |
| scifort_signal_spline2d_bridge | qspline2d_real |  |  | scifort_signal_spline2d_qspline2d_real |  | signal_spline2d.qspline2d_real |
| scifort_signal_spline2d_bridge | spline_filter_complex |  |  | scifort_signal_spline2d_spline_filter_complex |  | signal_spline2d.spline_filter_complex |
| scifort_signal_spline2d_bridge | spline_filter_real |  |  | scifort_signal_spline2d_spline_filter_real |  | signal_spline2d.spline_filter_real |
| scifort_signal_spline2d_bridge | symmetric_iir1 |  |  | scifort_signal_spline2d_symmetric_iir1 |  | signal_spline2d.symmetric_iir1 |
| scifort_signal_spline2d_bridge | symmetric_iir2 |  |  | scifort_signal_spline2d_symmetric_iir2 |  | signal_spline2d.symmetric_iir2 |
| scifort_signal_spline2d_eval_bridge | c_eval_complex_matrix |  |  | scifort_signal_spline2d_eval_c_eval_complex_matrix |  | signal_spline2d_eval.c_eval_complex_matrix |
| scifort_signal_spline2d_eval_bridge | c_eval_complex_scalar |  |  | scifort_signal_spline2d_eval_c_eval_complex_scalar |  | signal_spline2d_eval.c_eval_complex_scalar |
| scifort_signal_spline2d_eval_bridge | c_eval_complex_vector |  |  | scifort_signal_spline2d_eval_c_eval_complex_vector |  | signal_spline2d_eval.c_eval_complex_vector |
| scifort_signal_spline2d_eval_bridge | c_eval_real_matrix |  |  | scifort_signal_spline2d_eval_c_eval_real_matrix |  | signal_spline2d_eval.c_eval_real_matrix |
| scifort_signal_spline2d_eval_bridge | c_eval_real_scalar |  |  | scifort_signal_spline2d_eval_c_eval_real_scalar |  | signal_spline2d_eval.c_eval_real_scalar |
| scifort_signal_spline2d_eval_bridge | c_eval_real_vector |  |  | scifort_signal_spline2d_eval_c_eval_real_vector |  | signal_spline2d_eval.c_eval_real_vector |
| scifort_signal_spline2d_eval_bridge | c_grid_complex_matrix |  |  | scifort_signal_spline2d_eval_c_grid_complex_matrix |  | signal_spline2d_eval.c_grid_complex_matrix |
| scifort_signal_spline2d_eval_bridge | c_grid_real_matrix |  |  | scifort_signal_spline2d_eval_c_grid_real_matrix |  | signal_spline2d_eval.c_grid_real_matrix |
| scifort_signal_spline2d_eval_bridge | q_eval_complex_matrix |  |  | scifort_signal_spline2d_eval_q_eval_complex_matrix |  | signal_spline2d_eval.q_eval_complex_matrix |
| scifort_signal_spline2d_eval_bridge | q_eval_complex_scalar |  |  | scifort_signal_spline2d_eval_q_eval_complex_scalar |  | signal_spline2d_eval.q_eval_complex_scalar |
| scifort_signal_spline2d_eval_bridge | q_eval_complex_vector |  |  | scifort_signal_spline2d_eval_q_eval_complex_vector |  | signal_spline2d_eval.q_eval_complex_vector |
| scifort_signal_spline2d_eval_bridge | q_eval_real_matrix |  |  | scifort_signal_spline2d_eval_q_eval_real_matrix |  | signal_spline2d_eval.q_eval_real_matrix |
| scifort_signal_spline2d_eval_bridge | q_eval_real_scalar |  |  | scifort_signal_spline2d_eval_q_eval_real_scalar |  | signal_spline2d_eval.q_eval_real_scalar |
| scifort_signal_spline2d_eval_bridge | q_eval_real_vector |  |  | scifort_signal_spline2d_eval_q_eval_real_vector |  | signal_spline2d_eval.q_eval_real_vector |
| scifort_signal_spline2d_eval_bridge | q_grid_complex_matrix |  |  | scifort_signal_spline2d_eval_q_grid_complex_matrix |  | signal_spline2d_eval.q_grid_complex_matrix |
| scifort_signal_spline2d_eval_bridge | q_grid_real_matrix |  |  | scifort_signal_spline2d_eval_q_grid_real_matrix |  | signal_spline2d_eval.q_grid_real_matrix |
| scifort_signal_spline_bridge | cubic_coeff_complex |  |  | scifort_signal_spline_cubic_coeff_complex |  | signal_spline.cubic_coeff_complex |
| scifort_signal_spline_bridge | cubic_coeff_real |  |  | scifort_signal_spline_cubic_coeff_real |  | signal_spline.cubic_coeff_real |
| scifort_signal_spline_bridge | cubic_eval_complex |  |  | scifort_signal_spline_cubic_eval_complex |  | signal_spline.cubic_eval_complex |
| scifort_signal_spline_bridge | cubic_eval_complex_scalar |  |  | scifort_signal_spline_cubic_eval_complex_scalar |  | signal_spline.cubic_eval_complex_scalar |
| scifort_signal_spline_bridge | cubic_eval_real |  |  | scifort_signal_spline_cubic_eval_real |  | signal_spline.cubic_eval_real |
| scifort_signal_spline_bridge | cubic_eval_real_scalar |  |  | scifort_signal_spline_cubic_eval_real_scalar |  | signal_spline.cubic_eval_real_scalar |
| scifort_signal_spline_bridge | quadratic_coeff_complex |  |  | scifort_signal_spline_quadratic_coeff_complex |  | signal_spline.quadratic_coeff_complex |
| scifort_signal_spline_bridge | quadratic_coeff_real |  |  | scifort_signal_spline_quadratic_coeff_real |  | signal_spline.quadratic_coeff_real |
| scifort_signal_spline_bridge | quadratic_eval_complex |  |  | scifort_signal_spline_quadratic_eval_complex |  | signal_spline.quadratic_eval_complex |
| scifort_signal_spline_bridge | quadratic_eval_complex_scalar |  |  | scifort_signal_spline_quadratic_eval_complex_scalar |  | signal_spline.quadratic_eval_complex_scalar |
| scifort_signal_spline_bridge | quadratic_eval_real |  |  | scifort_signal_spline_quadratic_eval_real |  | signal_spline.quadratic_eval_real |
| scifort_signal_spline_bridge | quadratic_eval_real_scalar |  |  | scifort_signal_spline_quadratic_eval_real_scalar |  | signal_spline.quadratic_eval_real_scalar |
| scifort_signal_state_space_bridge | ss2tf_complex |  |  | scifort_signal_state_space_ss2tf_complex |  | signal_state_space.ss2tf_complex |
| scifort_signal_state_space_bridge | ss2tf_real |  |  | scifort_signal_state_space_ss2tf_real |  | signal_state_space.ss2tf_real |
| scifort_signal_state_space_bridge | ss2zpk_complex |  |  | scifort_signal_state_space_ss2zpk_complex |  | signal_state_space.ss2zpk_complex |
| scifort_signal_state_space_bridge | ss2zpk_real |  |  | scifort_signal_state_space_ss2zpk_real |  | signal_state_space.ss2zpk_real |
| scifort_signal_state_space_bridge | tf2ss_complex |  |  | scifort_signal_state_space_tf2ss_complex |  | signal_state_space.tf2ss_complex |
| scifort_signal_state_space_bridge | tf2ss_complex_multi |  |  | scifort_signal_state_space_tf2ss_complex_multi |  | signal_state_space.tf2ss_complex_multi |
| scifort_signal_state_space_bridge | tf2ss_real |  |  | scifort_signal_state_space_tf2ss_real |  | signal_state_space.tf2ss_real |
| scifort_signal_state_space_bridge | tf2ss_real_multi |  |  | scifort_signal_state_space_tf2ss_real_multi |  | signal_state_space.tf2ss_real_multi |
| scifort_signal_state_space_bridge | zpk2ss_complex |  |  | scifort_signal_state_space_zpk2ss_complex |  | signal_state_space.zpk2ss_complex |
| scifort_signal_state_space_bridge | zpk2ss_complex_real_gain |  |  | scifort_signal_state_space_zpk2ss_complex_real_gain |  | signal_state_space.zpk2ss_complex_real_gain |
| scifort_signal_state_space_bridge | zpk2ss_real |  |  | scifort_signal_state_space_zpk2ss_real |  | signal_state_space.zpk2ss_real |
| scifort_signal_state_space_bridge | zpk2ss_real_complex_gain |  |  | scifort_signal_state_space_zpk2ss_real_complex_gain |  | signal_state_space.zpk2ss_real_complex_gain |
| scifort_signal_symiir_bridge | symiirorder1_complex |  |  | scifort_signal_symiir_symiirorder1_complex |  | signal_symiir.symiirorder1_complex |
| scifort_signal_symiir_bridge | symiirorder1_complex2d |  |  | scifort_signal_symiir_symiirorder1_complex2d |  | signal_symiir.symiirorder1_complex2d |
| scifort_signal_symiir_bridge | symiirorder1_real |  |  | scifort_signal_symiir_symiirorder1_real |  | signal_symiir.symiirorder1_real |
| scifort_signal_symiir_bridge | symiirorder1_real2d |  |  | scifort_signal_symiir_symiirorder1_real2d |  | signal_symiir.symiirorder1_real2d |
| scifort_signal_symiir_bridge | symiirorder2_complex |  |  | scifort_signal_symiir_symiirorder2_complex |  | signal_symiir.symiirorder2_complex |
| scifort_signal_symiir_bridge | symiirorder2_complex2d |  |  | scifort_signal_symiir_symiirorder2_complex2d |  | signal_symiir.symiirorder2_complex2d |
| scifort_signal_symiir_bridge | symiirorder2_real |  |  | scifort_signal_symiir_symiirorder2_real |  | signal_symiir.symiirorder2_real |
| scifort_signal_symiir_bridge | symiirorder2_real2d |  |  | scifort_signal_symiir_symiirorder2_real2d |  | signal_symiir.symiirorder2_real2d |
| scifort_signal_tf_normalize_bridge | normalize_cc |  |  | scifort_signal_tf_normalize_normalize_cc |  | signal_tf_normalize.normalize_cc |
| scifort_signal_tf_normalize_bridge | normalize_cc2 |  |  | scifort_signal_tf_normalize_normalize_cc2 |  | signal_tf_normalize.normalize_cc2 |
| scifort_signal_tf_normalize_bridge | normalize_cr |  |  | scifort_signal_tf_normalize_normalize_cr |  | signal_tf_normalize.normalize_cr |
| scifort_signal_tf_normalize_bridge | normalize_cr2 |  |  | scifort_signal_tf_normalize_normalize_cr2 |  | signal_tf_normalize.normalize_cr2 |
| scifort_signal_tf_normalize_bridge | normalize_rc |  |  | scifort_signal_tf_normalize_normalize_rc |  | signal_tf_normalize.normalize_rc |
| scifort_signal_tf_normalize_bridge | normalize_rc2 |  |  | scifort_signal_tf_normalize_normalize_rc2 |  | signal_tf_normalize.normalize_rc2 |
| scifort_signal_tf_normalize_bridge | normalize_rr |  |  | scifort_signal_tf_normalize_normalize_rr |  | signal_tf_normalize.normalize_rr |
| scifort_signal_tf_normalize_bridge | normalize_rr2 |  |  | scifort_signal_tf_normalize_normalize_rr2 |  | signal_tf_normalize.normalize_rr2 |
| scifort_signal_timefreq_nd_bridge | spectrogram_cc |  |  | scifort_signal_timefreq_nd_spectrogram_cc |  | signal_timefreq_nd.spectrogram_cc |
| scifort_signal_timefreq_nd_bridge | spectrogram_cr |  |  | scifort_signal_timefreq_nd_spectrogram_cr |  | signal_timefreq_nd.spectrogram_cr |
| scifort_signal_timefreq_nd_bridge | spectrogram_rc |  |  | scifort_signal_timefreq_nd_spectrogram_rc |  | signal_timefreq_nd.spectrogram_rc |
| scifort_signal_timefreq_nd_bridge | spectrogram_rr |  |  | scifort_signal_timefreq_nd_spectrogram_rr |  | signal_timefreq_nd.spectrogram_rr |
| scifort_signal_timefreq_nd_bridge | stft_complex |  |  | scifort_signal_timefreq_nd_stft_complex |  | signal_timefreq_nd.stft_complex |
| scifort_signal_timefreq_nd_bridge | stft_real |  |  | scifort_signal_timefreq_nd_stft_real |  | signal_timefreq_nd.stft_real |
| scifort_signal_unique_roots_bridge | unique_roots_complex |  |  | scifort_signal_unique_roots_unique_roots_complex |  | signal_unique_roots.unique_roots_complex |
| scifort_signal_unique_roots_bridge | unique_roots_real |  |  | scifort_signal_unique_roots_unique_roots_real |  | signal_unique_roots.unique_roots_real |
| scifort_signal_waveforms_bridge | chirp |  |  | scifort_signal_waveforms_chirp |  | signal_waveforms.chirp |
| scifort_signal_waveforms_bridge | chirp_complex |  |  | scifort_signal_waveforms_chirp_complex |  | signal_waveforms.chirp_complex |
| scifort_signal_waveforms_bridge | gausspulse |  |  | scifort_signal_waveforms_gausspulse |  | signal_waveforms.gausspulse |
| scifort_signal_waveforms_bridge | gausspulse_cutoff |  |  | scifort_signal_waveforms_gausspulse_cutoff |  | signal_waveforms.gausspulse_cutoff |
| scifort_signal_waveforms_bridge | sweep_poly |  |  | scifort_signal_waveforms_sweep_poly |  | signal_waveforms.sweep_poly |
| scifort_signal_whittaker_bridge | whittaker_henderson |  |  | scifort_signal_whittaker_whittaker_henderson |  | signal_whittaker.whittaker_henderson |
| scifort_signal_window_factory_bridge | get_window |  |  | scifort_signal_window_factory_get_window |  | signal_window_factory.get_window |
| scifort_signal_window_factory_bridge | spectral_named_window |  |  | scifort_signal_window_factory_spectral_named_window |  | signal_window_factory.spectral_named_window |
| scifort_signal_windows_bridge | chebwin |  |  | scifort_signal_windows_chebwin |  | signal_windows.chebwin |
| scifort_signal_windows_bridge | general_cosine |  |  | scifort_signal_windows_general_cosine |  | signal_windows.general_cosine |
| scifort_signal_windows_bridge | kaiser_bessel_derived |  |  | scifort_signal_windows_kaiser_bessel_derived |  | signal_windows.kaiser_bessel_derived |
| scifort_signal_windows_bridge | taylor |  |  | scifort_signal_windows_taylor |  | signal_windows.taylor |
| scifort_signal_windows_bridge | window_samples |  |  | scifort_signal_windows_window_samples |  | signal_windows.window_samples |
| scifort_signal_zpk_conversion_bridge | sos2zpk_complex |  |  | scifort_signal_zpk_conversion_sos2zpk_complex |  | signal_zpk_conversion.sos2zpk_complex |
| scifort_signal_zpk_conversion_bridge | sos2zpk_real |  |  | scifort_signal_zpk_conversion_sos2zpk_real |  | signal_zpk_conversion.sos2zpk_real |
| scifort_signal_zpk_conversion_bridge | tf2sos_complex |  |  | scifort_signal_zpk_conversion_tf2sos_complex |  | signal_zpk_conversion.tf2sos_complex |
| scifort_signal_zpk_conversion_bridge | tf2sos_real |  |  | scifort_signal_zpk_conversion_tf2sos_real |  | signal_zpk_conversion.tf2sos_real |
| scifort_signal_zpk_conversion_bridge | tf2zpk_complex |  |  | scifort_signal_zpk_conversion_tf2zpk_complex |  | signal_zpk_conversion.tf2zpk_complex |
| scifort_signal_zpk_conversion_bridge | tf2zpk_real |  |  | scifort_signal_zpk_conversion_tf2zpk_real |  | signal_zpk_conversion.tf2zpk_real |
| scifort_signal_zpk_conversion_bridge | zpk2sos_complex |  |  | scifort_signal_zpk_conversion_zpk2sos_complex |  | signal_zpk_conversion.zpk2sos_complex |
| scifort_signal_zpk_conversion_bridge | zpk2sos_real_gain |  |  | scifort_signal_zpk_conversion_zpk2sos_real_gain |  | signal_zpk_conversion.zpk2sos_real_gain |
| scifort_signal_zpk_conversion_bridge | zpk2sos_real_roots |  |  | scifort_signal_zpk_conversion_zpk2sos_real_roots |  | signal_zpk_conversion.zpk2sos_real_roots |
| scifort_signal_zpk_conversion_bridge | zpk2sos_real_roots_complex_gain |  |  | scifort_signal_zpk_conversion_zpk2sos_real_roots_complex_gain |  | signal_zpk_conversion.zpk2sos_real_roots_complex_gain |
| scifort_signal_zpk_conversion_bridge | zpk2tf_complex |  |  | scifort_signal_zpk_conversion_zpk2tf_complex |  | signal_zpk_conversion.zpk2tf_complex |
| scifort_signal_zpk_conversion_bridge | zpk2tf_real_gain |  |  | scifort_signal_zpk_conversion_zpk2tf_real_gain |  | signal_zpk_conversion.zpk2tf_real_gain |
| scifort_signal_zpk_conversion_bridge | zpk2tf_real_roots |  |  | scifort_signal_zpk_conversion_zpk2tf_real_roots |  | signal_zpk_conversion.zpk2tf_real_roots |
| scifort_signal_zpk_conversion_bridge | zpk2tf_real_roots_complex_gain |  |  | scifort_signal_zpk_conversion_zpk2tf_real_roots_complex_gain |  | signal_zpk_conversion.zpk2tf_real_roots_complex_gain |
| scifort_signal_zpk_design_bridge | iirfilter_zpk |  |  | scifort_signal_zpk_design_iirfilter_zpk |  | signal_zpk_design.iirfilter_zpk |
| scifort_skellam_probability_bridge | skellam_cdf | scifort_skellam_cdf_f64 | scifort_skellam_cdf_vec_f64 |  | scifort_skellam_cdf_elementwise_f64 | skellam.cdf |
| scifort_skellam_probability_bridge | skellam_isf | scifort_skellam_isf_f64 | scifort_skellam_isf_vec_f64 |  | scifort_skellam_isf_elementwise_f64 | skellam.isf |
| scifort_skellam_probability_bridge | skellam_logcdf | scifort_skellam_logcdf_f64 | scifort_skellam_logcdf_vec_f64 |  | scifort_skellam_logcdf_elementwise_f64 | skellam.logcdf |
| scifort_skellam_probability_bridge | skellam_logpmf | scifort_skellam_logpmf_f64 | scifort_skellam_logpmf_vec_f64 |  | scifort_skellam_logpmf_elementwise_f64 | skellam.logpmf |
| scifort_skellam_probability_bridge | skellam_logsf | scifort_skellam_logsf_f64 | scifort_skellam_logsf_vec_f64 |  | scifort_skellam_logsf_elementwise_f64 | skellam.logsf |
| scifort_skellam_probability_bridge | skellam_pmf | scifort_skellam_pmf_f64 | scifort_skellam_pmf_vec_f64 |  | scifort_skellam_pmf_elementwise_f64 | skellam.pmf |
| scifort_skellam_probability_bridge | skellam_ppf | scifort_skellam_ppf_f64 | scifort_skellam_ppf_vec_f64 |  | scifort_skellam_ppf_elementwise_f64 | skellam.ppf |
| scifort_skellam_probability_bridge | skellam_sf | scifort_skellam_sf_f64 | scifort_skellam_sf_vec_f64 |  | scifort_skellam_sf_elementwise_f64 | skellam.sf |
| scifort_skewcauchy_probability_bridge | skewcauchy_cdf | scifort_skewcauchy_cdf_f64 | scifort_skewcauchy_cdf_vec_f64 |  | scifort_skewcauchy_cdf_elementwise_f64 | skewcauchy.cdf |
| scifort_skewcauchy_probability_bridge | skewcauchy_isf | scifort_skewcauchy_isf_f64 | scifort_skewcauchy_isf_vec_f64 |  | scifort_skewcauchy_isf_elementwise_f64 | skewcauchy.isf |
| scifort_skewcauchy_probability_bridge | skewcauchy_logcdf | scifort_skewcauchy_logcdf_f64 | scifort_skewcauchy_logcdf_vec_f64 |  | scifort_skewcauchy_logcdf_elementwise_f64 | skewcauchy.logcdf |
| scifort_skewcauchy_probability_bridge | skewcauchy_logpdf | scifort_skewcauchy_logpdf_f64 | scifort_skewcauchy_logpdf_vec_f64 |  | scifort_skewcauchy_logpdf_elementwise_f64 | skewcauchy.logpdf |
| scifort_skewcauchy_probability_bridge | skewcauchy_logsf | scifort_skewcauchy_logsf_f64 | scifort_skewcauchy_logsf_vec_f64 |  | scifort_skewcauchy_logsf_elementwise_f64 | skewcauchy.logsf |
| scifort_skewcauchy_probability_bridge | skewcauchy_pdf | scifort_skewcauchy_pdf_f64 | scifort_skewcauchy_pdf_vec_f64 |  | scifort_skewcauchy_pdf_elementwise_f64 | skewcauchy.pdf |
| scifort_skewcauchy_probability_bridge | skewcauchy_ppf | scifort_skewcauchy_ppf_f64 | scifort_skewcauchy_ppf_vec_f64 |  | scifort_skewcauchy_ppf_elementwise_f64 | skewcauchy.ppf |
| scifort_skewcauchy_probability_bridge | skewcauchy_sf | scifort_skewcauchy_sf_f64 | scifort_skewcauchy_sf_vec_f64 |  | scifort_skewcauchy_sf_elementwise_f64 | skewcauchy.sf |
| scifort_skewnorm_probability_bridge | skewnorm_cdf | scifort_skewnorm_cdf_f64 | scifort_skewnorm_cdf_vec_f64 |  | scifort_skewnorm_cdf_elementwise_f64 | skewnorm.cdf |
| scifort_skewnorm_probability_bridge | skewnorm_isf | scifort_skewnorm_isf_f64 | scifort_skewnorm_isf_vec_f64 |  | scifort_skewnorm_isf_elementwise_f64 | skewnorm.isf |
| scifort_skewnorm_probability_bridge | skewnorm_logcdf | scifort_skewnorm_logcdf_f64 | scifort_skewnorm_logcdf_vec_f64 |  | scifort_skewnorm_logcdf_elementwise_f64 | skewnorm.logcdf |
| scifort_skewnorm_probability_bridge | skewnorm_logpdf | scifort_skewnorm_logpdf_f64 | scifort_skewnorm_logpdf_vec_f64 |  | scifort_skewnorm_logpdf_elementwise_f64 | skewnorm.logpdf |
| scifort_skewnorm_probability_bridge | skewnorm_logsf | scifort_skewnorm_logsf_f64 | scifort_skewnorm_logsf_vec_f64 |  | scifort_skewnorm_logsf_elementwise_f64 | skewnorm.logsf |
| scifort_skewnorm_probability_bridge | skewnorm_pdf | scifort_skewnorm_pdf_f64 | scifort_skewnorm_pdf_vec_f64 |  | scifort_skewnorm_pdf_elementwise_f64 | skewnorm.pdf |
| scifort_skewnorm_probability_bridge | skewnorm_ppf | scifort_skewnorm_ppf_f64 | scifort_skewnorm_ppf_vec_f64 |  | scifort_skewnorm_ppf_elementwise_f64 | skewnorm.ppf |
| scifort_skewnorm_probability_bridge | skewnorm_sf | scifort_skewnorm_sf_f64 | scifort_skewnorm_sf_vec_f64 |  | scifort_skewnorm_sf_elementwise_f64 | skewnorm.sf |
| scifort_sparse_complex_bridge | csc_complex_from_coo |  |  | scifort_sparse_complex_csc_complex_from_coo |  | sparse_complex.csc_complex_from_coo |
| scifort_sparse_complex_bridge | csc_complex_from_dense |  |  | scifort_sparse_complex_csc_complex_from_dense |  | sparse_complex.csc_complex_from_dense |
| scifort_sparse_complex_bridge | csc_complex_hermitian |  |  | scifort_sparse_complex_csc_complex_hermitian |  | sparse_complex.csc_complex_hermitian |
| scifort_sparse_complex_bridge | csc_complex_matvec |  |  | scifort_sparse_complex_csc_complex_matvec |  | sparse_complex.csc_complex_matvec |
| scifort_sparse_complex_bridge | csc_complex_to_csr |  |  | scifort_sparse_complex_csc_complex_to_csr |  | sparse_complex.csc_complex_to_csr |
| scifort_sparse_complex_bridge | csc_complex_to_dense |  |  | scifort_sparse_complex_csc_complex_to_dense |  | sparse_complex.csc_complex_to_dense |
| scifort_sparse_complex_bridge | csc_complex_transpose |  |  | scifort_sparse_complex_csc_complex_transpose |  | sparse_complex.csc_complex_transpose |
| scifort_sparse_complex_bridge | csr_complex_conjugate |  |  | scifort_sparse_complex_csr_complex_conjugate |  | sparse_complex.csr_complex_conjugate |
| scifort_sparse_complex_bridge | csr_complex_from_coo |  |  | scifort_sparse_complex_csr_complex_from_coo |  | sparse_complex.csr_complex_from_coo |
| scifort_sparse_complex_bridge | csr_complex_from_coo_nd |  |  | scifort_sparse_complex_csr_complex_from_coo_nd |  | sparse_complex.csr_complex_from_coo_nd |
| scifort_sparse_complex_bridge | csr_complex_from_dense |  |  | scifort_sparse_complex_csr_complex_from_dense |  | sparse_complex.csr_complex_from_dense |
| scifort_sparse_complex_bridge | csr_complex_from_real |  |  | scifort_sparse_complex_csr_complex_from_real |  | sparse_complex.csr_complex_from_real |
| scifort_sparse_complex_bridge | csr_complex_hermitian |  |  | scifort_sparse_complex_csr_complex_hermitian |  | sparse_complex.csr_complex_hermitian |
| scifort_sparse_complex_bridge | csr_complex_matmat |  |  | scifort_sparse_complex_csr_complex_matmat |  | sparse_complex.csr_complex_matmat |
| scifort_sparse_complex_bridge | csr_complex_matvec |  |  | scifort_sparse_complex_csr_complex_matvec |  | sparse_complex.csr_complex_matvec |
| scifort_sparse_complex_bridge | csr_complex_to_coo_nd |  |  | scifort_sparse_complex_csr_complex_to_coo_nd |  | sparse_complex.csr_complex_to_coo_nd |
| scifort_sparse_complex_bridge | csr_complex_to_csc |  |  | scifort_sparse_complex_csr_complex_to_csc |  | sparse_complex.csr_complex_to_csc |
| scifort_sparse_complex_bridge | csr_complex_to_dense |  |  | scifort_sparse_complex_csr_complex_to_dense |  | sparse_complex.csr_complex_to_dense |
| scifort_sparse_complex_bridge | csr_complex_transpose |  |  | scifort_sparse_complex_csr_complex_transpose |  | sparse_complex.csr_complex_transpose |
| scifort_sparse_complex_bridge | valid_csc_complex |  |  | scifort_sparse_complex_valid_csc_complex |  | sparse_complex.valid_csc_complex |
| scifort_sparse_complex_bridge | valid_csr_complex |  |  | scifort_sparse_complex_valid_csr_complex |  | sparse_complex.valid_csr_complex |
| scifort_sparse_constructors_bridge | csr_diags_array |  |  | scifort_sparse_constructors_csr_diags_array |  | sparse_constructors.csr_diags_array |
| scifort_sparse_constructors_bridge | csr_rand |  |  | scifort_sparse_constructors_csr_rand |  | sparse_constructors.csr_rand |
| scifort_sparse_constructors_bridge | csr_random |  |  | scifort_sparse_constructors_csr_random |  | sparse_constructors.csr_random |
| scifort_sparse_constructors_bridge | csr_random_array |  |  | scifort_sparse_constructors_csr_random_array |  | sparse_constructors.csr_random_array |
| scifort_sparse_coo_bridge | coo_eliminate_zeros |  |  | scifort_sparse_coo_coo_eliminate_zeros |  | sparse_coo.coo_eliminate_zeros |
| scifort_sparse_coo_bridge | coo_find |  |  | scifort_sparse_coo_coo_find |  | sparse_coo.coo_find |
| scifort_sparse_coo_bridge | coo_from_csc |  |  | scifort_sparse_coo_coo_from_csc |  | sparse_coo.coo_from_csc |
| scifort_sparse_coo_bridge | coo_from_csr |  |  | scifort_sparse_coo_coo_from_csr |  | sparse_coo.coo_from_csr |
| scifort_sparse_coo_bridge | coo_from_dense |  |  | scifort_sparse_coo_coo_from_dense |  | sparse_coo.coo_from_dense |
| scifort_sparse_coo_bridge | coo_from_triplets |  |  | scifort_sparse_coo_coo_from_triplets |  | sparse_coo.coo_from_triplets |
| scifort_sparse_coo_bridge | coo_get |  |  | scifort_sparse_coo_coo_get |  | sparse_coo.coo_get |
| scifort_sparse_coo_bridge | coo_matvec |  |  | scifort_sparse_coo_coo_matvec |  | sparse_coo.coo_matvec |
| scifort_sparse_coo_bridge | coo_sum_duplicates |  |  | scifort_sparse_coo_coo_sum_duplicates |  | sparse_coo.coo_sum_duplicates |
| scifort_sparse_coo_bridge | coo_to_csc |  |  | scifort_sparse_coo_coo_to_csc |  | sparse_coo.coo_to_csc |
| scifort_sparse_coo_bridge | coo_to_csr |  |  | scifort_sparse_coo_coo_to_csr |  | sparse_coo.coo_to_csr |
| scifort_sparse_coo_bridge | coo_to_dense |  |  | scifort_sparse_coo_coo_to_dense |  | sparse_coo.coo_to_dense |
| scifort_sparse_coo_bridge | coo_transpose |  |  | scifort_sparse_coo_coo_transpose |  | sparse_coo.coo_transpose |
| scifort_sparse_coo_bridge | csc_find |  |  | scifort_sparse_coo_csc_find |  | sparse_coo.csc_find |
| scifort_sparse_coo_bridge | csr_find |  |  | scifort_sparse_coo_csr_find |  | sparse_coo.csr_find |
| scifort_sparse_coo_bridge | sparse_find_coo |  |  | scifort_sparse_coo_sparse_find_coo |  | sparse_coo.sparse_find_coo |
| scifort_sparse_coo_bridge | sparse_find_csc |  |  | scifort_sparse_coo_sparse_find_csc |  | sparse_coo.sparse_find_csc |
| scifort_sparse_coo_bridge | sparse_find_csr |  |  | scifort_sparse_coo_sparse_find_csr |  | sparse_coo.sparse_find_csr |
| scifort_sparse_coo_bridge | valid_coo |  |  | scifort_sparse_coo_valid_coo |  | sparse_coo.valid_coo |
| scifort_sparse_coo_fields_bridge | coo_col |  |  | scifort_sparse_coo_fields_coo_col |  | sparse_coo_fields.coo_col |
| scifort_sparse_coo_fields_bridge | coo_data |  |  | scifort_sparse_coo_fields_coo_data |  | sparse_coo_fields.coo_data |
| scifort_sparse_coo_fields_bridge | coo_from_fields |  |  | scifort_sparse_coo_fields_coo_from_fields |  | sparse_coo_fields.coo_from_fields |
| scifort_sparse_coo_fields_bridge | coo_n_cols |  |  | scifort_sparse_coo_fields_coo_n_cols |  | sparse_coo_fields.coo_n_cols |
| scifort_sparse_coo_fields_bridge | coo_n_rows |  |  | scifort_sparse_coo_fields_coo_n_rows |  | sparse_coo_fields.coo_n_rows |
| scifort_sparse_coo_fields_bridge | coo_nd_coords |  |  | scifort_sparse_coo_fields_coo_nd_coords |  | sparse_coo_fields.coo_nd_coords |
| scifort_sparse_coo_fields_bridge | coo_nd_data |  |  | scifort_sparse_coo_fields_coo_nd_data |  | sparse_coo_fields.coo_nd_data |
| scifort_sparse_coo_fields_bridge | coo_nd_from_fields |  |  | scifort_sparse_coo_fields_coo_nd_from_fields |  | sparse_coo_fields.coo_nd_from_fields |
| scifort_sparse_coo_fields_bridge | coo_nd_shape |  |  | scifort_sparse_coo_fields_coo_nd_shape |  | sparse_coo_fields.coo_nd_shape |
| scifort_sparse_coo_fields_bridge | coo_row |  |  | scifort_sparse_coo_fields_coo_row |  | sparse_coo_fields.coo_row |
| scifort_sparse_coo_nd_bool_bridge | coo_nd_bool_and |  |  | scifort_sparse_bool_coo_nd_bool_and |  | sparse_coo_nd_bool.coo_nd_bool_and |
| scifort_sparse_coo_nd_bool_bridge | coo_nd_bool_compare_scalar |  |  | scifort_sparse_bool_coo_nd_bool_compare_scalar |  | sparse_coo_nd_bool.coo_nd_bool_compare_scalar |
| scifort_sparse_coo_nd_bool_bridge | coo_nd_bool_count_true |  |  | scifort_sparse_bool_coo_nd_bool_count_true |  | sparse_coo_nd_bool.coo_nd_bool_count_true |
| scifort_sparse_coo_nd_bool_bridge | coo_nd_bool_difference |  |  | scifort_sparse_bool_coo_nd_bool_difference |  | sparse_coo_nd_bool.coo_nd_bool_difference |
| scifort_sparse_coo_nd_bool_bridge | coo_nd_bool_filter |  |  | scifort_sparse_bool_coo_nd_bool_filter |  | sparse_coo_nd_bool.coo_nd_bool_filter |
| scifort_sparse_coo_nd_bool_bridge | coo_nd_bool_from_coo |  |  | scifort_sparse_bool_coo_nd_bool_from_coo |  | sparse_coo_nd_bool.coo_nd_bool_from_coo |
| scifort_sparse_coo_nd_bool_bridge | coo_nd_bool_from_points |  |  | scifort_sparse_bool_coo_nd_bool_from_points |  | sparse_coo_nd_bool.coo_nd_bool_from_points |
| scifort_sparse_coo_nd_bool_bridge | coo_nd_bool_get |  |  | scifort_sparse_bool_coo_nd_bool_get |  | sparse_coo_nd_bool.coo_nd_bool_get |
| scifort_sparse_coo_nd_bool_bridge | coo_nd_bool_not |  |  | scifort_sparse_bool_coo_nd_bool_not |  | sparse_coo_nd_bool.coo_nd_bool_not |
| scifort_sparse_coo_nd_bool_bridge | coo_nd_bool_or |  |  | scifort_sparse_bool_coo_nd_bool_or |  | sparse_coo_nd_bool.coo_nd_bool_or |
| scifort_sparse_coo_nd_bool_bridge | coo_nd_bool_to_coo |  |  | scifort_sparse_bool_coo_nd_bool_to_coo |  | sparse_coo_nd_bool.coo_nd_bool_to_coo |
| scifort_sparse_coo_nd_bool_bridge | coo_nd_bool_xor |  |  | scifort_sparse_bool_coo_nd_bool_xor |  | sparse_coo_nd_bool.coo_nd_bool_xor |
| scifort_sparse_coo_nd_bool_bridge | valid_coo_nd_bool_mask |  |  | scifort_sparse_bool_valid_coo_nd_bool_mask |  | sparse_coo_nd_bool.valid_coo_nd_bool_mask |
| scifort_sparse_coo_nd_bool_reduce_bridge | coo_nd_bool_all |  |  | scifort_sparse_bool_coo_nd_bool_all |  | sparse_coo_nd_bool_reduce.coo_nd_bool_all |
| scifort_sparse_coo_nd_bool_reduce_bridge | coo_nd_bool_all_axis |  |  | scifort_sparse_bool_coo_nd_bool_all_axis |  | sparse_coo_nd_bool_reduce.coo_nd_bool_all_axis |
| scifort_sparse_coo_nd_bool_reduce_bridge | coo_nd_bool_and_broadcast |  |  | scifort_sparse_bool_coo_nd_bool_and_broadcast |  | sparse_coo_nd_bool_reduce.coo_nd_bool_and_broadcast |
| scifort_sparse_coo_nd_bool_reduce_bridge | coo_nd_bool_any |  |  | scifort_sparse_bool_coo_nd_bool_any |  | sparse_coo_nd_bool_reduce.coo_nd_bool_any |
| scifort_sparse_coo_nd_bool_reduce_bridge | coo_nd_bool_any_axis |  |  | scifort_sparse_bool_coo_nd_bool_any_axis |  | sparse_coo_nd_bool_reduce.coo_nd_bool_any_axis |
| scifort_sparse_coo_nd_bool_reduce_bridge | coo_nd_bool_broadcast_to |  |  | scifort_sparse_bool_coo_nd_bool_broadcast_to |  | sparse_coo_nd_bool_reduce.coo_nd_bool_broadcast_to |
| scifort_sparse_coo_nd_bool_reduce_bridge | coo_nd_bool_count_axis |  |  | scifort_sparse_bool_coo_nd_bool_count_axis |  | sparse_coo_nd_bool_reduce.coo_nd_bool_count_axis |
| scifort_sparse_coo_nd_bool_reduce_bridge | coo_nd_bool_count_get |  |  | scifort_sparse_bool_coo_nd_bool_count_get |  | sparse_coo_nd_bool_reduce.coo_nd_bool_count_get |
| scifort_sparse_coo_nd_bool_reduce_bridge | coo_nd_bool_difference_broadcast |  |  | scifort_sparse_bool_coo_nd_bool_difference_broadcast |  | sparse_coo_nd_bool_reduce.coo_nd_bool_difference_broadcast |
| scifort_sparse_coo_nd_bool_reduce_bridge | coo_nd_bool_or_broadcast |  |  | scifort_sparse_bool_coo_nd_bool_or_broadcast |  | sparse_coo_nd_bool_reduce.coo_nd_bool_or_broadcast |
| scifort_sparse_coo_nd_bool_reduce_bridge | coo_nd_bool_xor_broadcast |  |  | scifort_sparse_bool_coo_nd_bool_xor_broadcast |  | sparse_coo_nd_bool_reduce.coo_nd_bool_xor_broadcast |
| scifort_sparse_coo_nd_bool_reduce_bridge | valid_coo_nd_bool_count_array |  |  | scifort_sparse_bool_valid_coo_nd_bool_count_array |  | sparse_coo_nd_bool_reduce.valid_coo_nd_bool_count_array |
| scifort_sparse_coo_nd_bridge | coo_nd_eliminate_zeros |  |  | scifort_sparse_coo_nd_coo_nd_eliminate_zeros |  | sparse_coo_nd.coo_nd_eliminate_zeros |
| scifort_sparse_coo_nd_bridge | coo_nd_from_coo |  |  | scifort_sparse_coo_nd_coo_nd_from_coo |  | sparse_coo_nd.coo_nd_from_coo |
| scifort_sparse_coo_nd_bridge | coo_nd_from_dense |  |  | scifort_sparse_coo_nd_coo_nd_from_dense |  | sparse_coo_nd.coo_nd_from_dense |
| scifort_sparse_coo_nd_bridge | coo_nd_from_dense_flat |  |  | scifort_sparse_coo_nd_coo_nd_from_dense_flat |  | sparse_coo_nd.coo_nd_from_dense_flat |
| scifort_sparse_coo_nd_bridge | coo_nd_from_triplets |  |  | scifort_sparse_coo_nd_coo_nd_from_triplets |  | sparse_coo_nd.coo_nd_from_triplets |
| scifort_sparse_coo_nd_bridge | coo_nd_get |  |  | scifort_sparse_coo_nd_coo_nd_get |  | sparse_coo_nd.coo_nd_get |
| scifort_sparse_coo_nd_bridge | coo_nd_is_canonical |  |  | scifort_sparse_coo_nd_coo_nd_is_canonical |  | sparse_coo_nd.coo_nd_is_canonical |
| scifort_sparse_coo_nd_bridge | coo_nd_reshape |  |  | scifort_sparse_coo_nd_coo_nd_reshape |  | sparse_coo_nd.coo_nd_reshape |
| scifort_sparse_coo_nd_bridge | coo_nd_sum_duplicates |  |  | scifort_sparse_coo_nd_coo_nd_sum_duplicates |  | sparse_coo_nd.coo_nd_sum_duplicates |
| scifort_sparse_coo_nd_bridge | coo_nd_to_coo |  |  | scifort_sparse_coo_nd_coo_nd_to_coo |  | sparse_coo_nd.coo_nd_to_coo |
| scifort_sparse_coo_nd_bridge | coo_nd_to_dense |  |  | scifort_sparse_coo_nd_coo_nd_to_dense |  | sparse_coo_nd.coo_nd_to_dense |
| scifort_sparse_coo_nd_bridge | coo_nd_to_dense_flat |  |  | scifort_sparse_coo_nd_coo_nd_to_dense_flat |  | sparse_coo_nd.coo_nd_to_dense_flat |
| scifort_sparse_coo_nd_bridge | coo_nd_transpose |  |  | scifort_sparse_coo_nd_coo_nd_transpose |  | sparse_coo_nd.coo_nd_transpose |
| scifort_sparse_coo_nd_bridge | valid_coo_nd |  |  | scifort_sparse_coo_nd_valid_coo_nd |  | sparse_coo_nd.valid_coo_nd |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_conjugate |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_conjugate |  | sparse_coo_nd_complex.coo_nd_complex_conjugate |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_eliminate_zeros |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_eliminate_zeros |  | sparse_coo_nd_complex.coo_nd_complex_eliminate_zeros |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_from_dense |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_from_dense |  | sparse_coo_nd_complex.coo_nd_complex_from_dense |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_from_dense_flat |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_from_dense_flat |  | sparse_coo_nd_complex.coo_nd_complex_from_dense_flat |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_from_real |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_from_real |  | sparse_coo_nd_complex.coo_nd_complex_from_real |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_from_triplets |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_from_triplets |  | sparse_coo_nd_complex.coo_nd_complex_from_triplets |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_get |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_get |  | sparse_coo_nd_complex.coo_nd_complex_get |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_hermitian |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_hermitian |  | sparse_coo_nd_complex.coo_nd_complex_hermitian |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_is_canonical |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_is_canonical |  | sparse_coo_nd_complex.coo_nd_complex_is_canonical |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_reshape |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_reshape |  | sparse_coo_nd_complex.coo_nd_complex_reshape |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_sum_duplicates |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_sum_duplicates |  | sparse_coo_nd_complex.coo_nd_complex_sum_duplicates |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_to_dense |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_to_dense |  | sparse_coo_nd_complex.coo_nd_complex_to_dense |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_to_dense_flat |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_to_dense_flat |  | sparse_coo_nd_complex.coo_nd_complex_to_dense_flat |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_to_real |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_to_real |  | sparse_coo_nd_complex.coo_nd_complex_to_real |
| scifort_sparse_coo_nd_complex_bridge | coo_nd_complex_transpose |  |  | scifort_sparse_coo_nd_complex_coo_nd_complex_transpose |  | sparse_coo_nd_complex.coo_nd_complex_transpose |
| scifort_sparse_coo_nd_complex_ops_bridge | coo_nd_complex_add |  |  | scifort_sparse_coo_nd_complex_ops_coo_nd_complex_add |  | sparse_coo_nd_complex_ops.coo_nd_complex_add |
| scifort_sparse_coo_nd_complex_ops_bridge | coo_nd_complex_broadcast_to |  |  | scifort_sparse_coo_nd_complex_ops_coo_nd_complex_broadcast_to |  | sparse_coo_nd_complex_ops.coo_nd_complex_broadcast_to |
| scifort_sparse_coo_nd_complex_ops_bridge | coo_nd_complex_multiply |  |  | scifort_sparse_coo_nd_complex_ops_coo_nd_complex_multiply |  | sparse_coo_nd_complex_ops.coo_nd_complex_multiply |
| scifort_sparse_coo_nd_complex_ops_bridge | coo_nd_complex_sum_all |  |  | scifort_sparse_coo_nd_complex_ops_coo_nd_complex_sum_all |  | sparse_coo_nd_complex_ops.coo_nd_complex_sum_all |
| scifort_sparse_coo_nd_complex_ops_bridge | coo_nd_complex_sum_axes |  |  | scifort_sparse_coo_nd_complex_ops_coo_nd_complex_sum_axes |  | sparse_coo_nd_complex_ops.coo_nd_complex_sum_axes |
| scifort_sparse_coo_nd_complex_ops_bridge | coo_nd_complex_sum_axis |  |  | scifort_sparse_coo_nd_complex_ops_coo_nd_complex_sum_axis |  | sparse_coo_nd_complex_ops.coo_nd_complex_sum_axis |
| scifort_sparse_coo_nd_complex_ops_bridge | coo_nd_complex_tensordot |  |  | scifort_sparse_coo_nd_complex_ops_coo_nd_complex_tensordot |  | sparse_coo_nd_complex_ops.coo_nd_complex_tensordot |
| scifort_sparse_coo_nd_complex_ops_bridge | coo_nd_complex_vdot |  |  | scifort_sparse_coo_nd_complex_ops_coo_nd_complex_vdot |  | sparse_coo_nd_complex_ops.coo_nd_complex_vdot |
| scifort_sparse_coo_nd_edit_bridge | coo_nd_mask_assign |  |  | scifort_sparse_coo_nd_edit_coo_nd_mask_assign |  | sparse_coo_nd_edit.coo_nd_mask_assign |
| scifort_sparse_coo_nd_edit_bridge | coo_nd_mask_axis |  |  | scifort_sparse_coo_nd_edit_coo_nd_mask_axis |  | sparse_coo_nd_edit.coo_nd_mask_axis |
| scifort_sparse_coo_nd_edit_bridge | coo_nd_mask_select |  |  | scifort_sparse_coo_nd_edit_coo_nd_mask_select |  | sparse_coo_nd_edit.coo_nd_mask_select |
| scifort_sparse_coo_nd_edit_bridge | coo_nd_scatter |  |  | scifort_sparse_coo_nd_edit_coo_nd_scatter |  | sparse_coo_nd_edit.coo_nd_scatter |
| scifort_sparse_coo_nd_filter_bridge | coo_nd_compare_scalar |  |  | scifort_sparse_coo_nd_filter_coo_nd_compare_scalar |  | sparse_coo_nd_filter.coo_nd_compare_scalar |
| scifort_sparse_coo_nd_filter_bridge | coo_nd_count_nonzero |  |  | scifort_sparse_coo_nd_filter_coo_nd_count_nonzero |  | sparse_coo_nd_filter.coo_nd_count_nonzero |
| scifort_sparse_coo_nd_filter_bridge | coo_nd_filter_points |  |  | scifort_sparse_coo_nd_filter_coo_nd_filter_points |  | sparse_coo_nd_filter.coo_nd_filter_points |
| scifort_sparse_coo_nd_filter_bridge | coo_nd_filter_sparse |  |  | scifort_sparse_coo_nd_filter_coo_nd_filter_sparse |  | sparse_coo_nd_filter.coo_nd_filter_sparse |
| scifort_sparse_coo_nd_filter_bridge | coo_nd_filter_value |  |  | scifort_sparse_coo_nd_filter_coo_nd_filter_value |  | sparse_coo_nd_filter.coo_nd_filter_value |
| scifort_sparse_coo_nd_index_bridge | coo_nd_all |  |  | scifort_sparse_coo_nd_index_coo_nd_all |  | sparse_coo_nd_index.coo_nd_all |
| scifort_sparse_coo_nd_index_bridge | coo_nd_at |  |  | scifort_sparse_coo_nd_index_coo_nd_at |  | sparse_coo_nd_index.coo_nd_at |
| scifort_sparse_coo_nd_index_bridge | coo_nd_gather |  |  | scifort_sparse_coo_nd_index_coo_nd_gather |  | sparse_coo_nd_index.coo_nd_gather |
| scifort_sparse_coo_nd_index_bridge | coo_nd_indices |  |  | scifort_sparse_coo_nd_index_coo_nd_indices |  | sparse_coo_nd_index.coo_nd_indices |
| scifort_sparse_coo_nd_index_bridge | coo_nd_select |  |  | scifort_sparse_coo_nd_index_coo_nd_select |  | sparse_coo_nd_index.coo_nd_select |
| scifort_sparse_coo_nd_index_bridge | coo_nd_slice |  |  | scifort_sparse_coo_nd_index_coo_nd_slice |  | sparse_coo_nd_index.coo_nd_slice |
| scifort_sparse_coo_nd_ops_bridge | coo_nd_add |  |  | scifort_sparse_coo_nd_ops_coo_nd_add |  | sparse_coo_nd_ops.coo_nd_add |
| scifort_sparse_coo_nd_ops_bridge | coo_nd_broadcast_to |  |  | scifort_sparse_coo_nd_ops_coo_nd_broadcast_to |  | sparse_coo_nd_ops.coo_nd_broadcast_to |
| scifort_sparse_coo_nd_ops_bridge | coo_nd_multiply |  |  | scifort_sparse_coo_nd_ops_coo_nd_multiply |  | sparse_coo_nd_ops.coo_nd_multiply |
| scifort_sparse_coo_nd_ops_bridge | coo_nd_sum_all |  |  | scifort_sparse_coo_nd_ops_coo_nd_sum_all |  | sparse_coo_nd_ops.coo_nd_sum_all |
| scifort_sparse_coo_nd_ops_bridge | coo_nd_sum_axes |  |  | scifort_sparse_coo_nd_ops_coo_nd_sum_axes |  | sparse_coo_nd_ops.coo_nd_sum_axes |
| scifort_sparse_coo_nd_ops_bridge | coo_nd_sum_axis |  |  | scifort_sparse_coo_nd_ops_coo_nd_sum_axis |  | sparse_coo_nd_ops.coo_nd_sum_axis |
| scifort_sparse_coo_nd_ops_bridge | coo_nd_tensordot |  |  | scifort_sparse_coo_nd_ops_coo_nd_tensordot |  | sparse_coo_nd_ops.coo_nd_tensordot |
| scifort_sparse_coo_record_bridge | valid_coo_nd_complex |  |  | scifort_sparse_coo_record_valid_coo_nd_complex |  | sparse_coo_record.valid_coo_nd_complex |
| scifort_sparse_core_bridge | bsr_from_dense |  |  | scifort_sparse_core_bsr_from_dense |  | sparse_core.bsr_from_dense |
| scifort_sparse_core_bridge | bsr_matvec |  |  | scifort_sparse_core_bsr_matvec |  | sparse_core.bsr_matvec |
| scifort_sparse_core_bridge | bsr_to_csr |  |  | scifort_sparse_core_bsr_to_csr |  | sparse_core.bsr_to_csr |
| scifort_sparse_core_bridge | bsr_to_dense |  |  | scifort_sparse_core_bsr_to_dense |  | sparse_core.bsr_to_dense |
| scifort_sparse_core_bridge | csc_from_coo |  |  | scifort_sparse_core_csc_from_coo |  | sparse_core.csc_from_coo |
| scifort_sparse_core_bridge | csc_from_dense |  |  | scifort_sparse_core_csc_from_dense |  | sparse_core.csc_from_dense |
| scifort_sparse_core_bridge | csc_matvec |  |  | scifort_sparse_core_csc_matvec |  | sparse_core.csc_matvec |
| scifort_sparse_core_bridge | csc_to_csr |  |  | scifort_sparse_core_csc_to_csr |  | sparse_core.csc_to_csr |
| scifort_sparse_core_bridge | csc_to_dense |  |  | scifort_sparse_core_csc_to_dense |  | sparse_core.csc_to_dense |
| scifort_sparse_core_bridge | csc_transpose |  |  | scifort_sparse_core_csc_transpose |  | sparse_core.csc_transpose |
| scifort_sparse_core_bridge | csr_add |  |  | scifort_sparse_core_csr_add |  | sparse_core.csr_add |
| scifort_sparse_core_bridge | csr_assign_coo |  |  | scifort_sparse_core_csr_assign_coo |  | sparse_core.csr_assign_coo |
| scifort_sparse_core_bridge | csr_assign_dense |  |  | scifort_sparse_core_csr_assign_dense |  | sparse_core.csr_assign_dense |
| scifort_sparse_core_bridge | csr_assign_scalar |  |  | scifort_sparse_core_csr_assign_scalar |  | sparse_core.csr_assign_scalar |
| scifort_sparse_core_bridge | csr_assign_sparse |  |  | scifort_sparse_core_csr_assign_sparse |  | sparse_core.csr_assign_sparse |
| scifort_sparse_core_bridge | csr_block |  |  | scifort_sparse_core_csr_block |  | sparse_core.csr_block |
| scifort_sparse_core_bridge | csr_block_diag |  |  | scifort_sparse_core_csr_block_diag |  | sparse_core.csr_block_diag |
| scifort_sparse_core_bridge | csr_bmat |  |  | scifort_sparse_core_csr_bmat |  | sparse_core.csr_bmat |
| scifort_sparse_core_bridge | csr_delete_columns |  |  | scifort_sparse_core_csr_delete_columns |  | sparse_core.csr_delete_columns |
| scifort_sparse_core_bridge | csr_delete_entries |  |  | scifort_sparse_core_csr_delete_entries |  | sparse_core.csr_delete_entries |
| scifort_sparse_core_bridge | csr_delete_rows |  |  | scifort_sparse_core_csr_delete_rows |  | sparse_core.csr_delete_rows |
| scifort_sparse_core_bridge | csr_diagonal |  |  | scifort_sparse_core_csr_diagonal |  | sparse_core.csr_diagonal |
| scifort_sparse_core_bridge | csr_diags |  |  | scifort_sparse_core_csr_diags |  | sparse_core.csr_diags |
| scifort_sparse_core_bridge | csr_elementwise_multiply |  |  | scifort_sparse_core_csr_elementwise_multiply |  | sparse_core.csr_elementwise_multiply |
| scifort_sparse_core_bridge | csr_eliminate_zeros |  |  | scifort_sparse_core_csr_eliminate_zeros |  | sparse_core.csr_eliminate_zeros |
| scifort_sparse_core_bridge | csr_eye |  |  | scifort_sparse_core_csr_eye |  | sparse_core.csr_eye |
| scifort_sparse_core_bridge | csr_from_coo |  |  | scifort_sparse_core_csr_from_coo |  | sparse_core.csr_from_coo |
| scifort_sparse_core_bridge | csr_from_dense |  |  | scifort_sparse_core_csr_from_dense |  | sparse_core.csr_from_dense |
| scifort_sparse_core_bridge | csr_get |  |  | scifort_sparse_core_csr_get |  | sparse_core.csr_get |
| scifort_sparse_core_bridge | csr_hstack |  |  | scifort_sparse_core_csr_hstack |  | sparse_core.csr_hstack |
| scifort_sparse_core_bridge | csr_kron |  |  | scifort_sparse_core_csr_kron |  | sparse_core.csr_kron |
| scifort_sparse_core_bridge | csr_kronsum |  |  | scifort_sparse_core_csr_kronsum |  | sparse_core.csr_kronsum |
| scifort_sparse_core_bridge | csr_matmul |  |  | scifort_sparse_core_csr_matmul |  | sparse_core.csr_matmul |
| scifort_sparse_core_bridge | csr_matvec |  |  | scifort_sparse_core_csr_matvec |  | sparse_core.csr_matvec |
| scifort_sparse_core_bridge | csr_reshape |  |  | scifort_sparse_core_csr_reshape |  | sparse_core.csr_reshape |
| scifort_sparse_core_bridge | csr_scale |  |  | scifort_sparse_core_csr_scale |  | sparse_core.csr_scale |
| scifort_sparse_core_bridge | csr_select |  |  | scifort_sparse_core_csr_select |  | sparse_core.csr_select |
| scifort_sparse_core_bridge | csr_set |  |  | scifort_sparse_core_csr_set |  | sparse_core.csr_set |
| scifort_sparse_core_bridge | csr_setdiag |  |  | scifort_sparse_core_csr_setdiag |  | sparse_core.csr_setdiag |
| scifort_sparse_core_bridge | csr_slice |  |  | scifort_sparse_core_csr_slice |  | sparse_core.csr_slice |
| scifort_sparse_core_bridge | csr_to_bsr |  |  | scifort_sparse_core_csr_to_bsr |  | sparse_core.csr_to_bsr |
| scifort_sparse_core_bridge | csr_to_coo |  |  | scifort_sparse_core_csr_to_coo |  | sparse_core.csr_to_coo |
| scifort_sparse_core_bridge | csr_to_csc |  |  | scifort_sparse_core_csr_to_csc |  | sparse_core.csr_to_csc |
| scifort_sparse_core_bridge | csr_to_dense |  |  | scifort_sparse_core_csr_to_dense |  | sparse_core.csr_to_dense |
| scifort_sparse_core_bridge | csr_to_dia |  |  | scifort_sparse_core_csr_to_dia |  | sparse_core.csr_to_dia |
| scifort_sparse_core_bridge | csr_transpose |  |  | scifort_sparse_core_csr_transpose |  | sparse_core.csr_transpose |
| scifort_sparse_core_bridge | csr_tril |  |  | scifort_sparse_core_csr_tril |  | sparse_core.csr_tril |
| scifort_sparse_core_bridge | csr_triu |  |  | scifort_sparse_core_csr_triu |  | sparse_core.csr_triu |
| scifort_sparse_core_bridge | csr_vstack |  |  | scifort_sparse_core_csr_vstack |  | sparse_core.csr_vstack |
| scifort_sparse_core_bridge | dia_from_data |  |  | scifort_sparse_core_dia_from_data |  | sparse_core.dia_from_data |
| scifort_sparse_core_bridge | dia_from_dense |  |  | scifort_sparse_core_dia_from_dense |  | sparse_core.dia_from_dense |
| scifort_sparse_core_bridge | dia_matvec |  |  | scifort_sparse_core_dia_matvec |  | sparse_core.dia_matvec |
| scifort_sparse_core_bridge | dia_to_csr |  |  | scifort_sparse_core_dia_to_csr |  | sparse_core.dia_to_csr |
| scifort_sparse_core_bridge | dia_to_dense |  |  | scifort_sparse_core_dia_to_dense |  | sparse_core.dia_to_dense |
| scifort_sparse_core_bridge | valid_bsr |  |  | scifort_sparse_core_valid_bsr |  | sparse_core.valid_bsr |
| scifort_sparse_core_bridge | valid_csc |  |  | scifort_sparse_core_valid_csc |  | sparse_core.valid_csc |
| scifort_sparse_core_bridge | valid_csr |  |  | scifort_sparse_core_valid_csr |  | sparse_core.valid_csr |
| scifort_sparse_core_bridge | valid_dia |  |  | scifort_sparse_core_valid_dia |  | sparse_core.valid_dia |
| scifort_sparse_dok_lil_bridge | dok_add |  |  | scifort_sparse_dok_lil_dok_add |  | sparse_dok_lil.dok_add |
| scifort_sparse_dok_lil_bridge | dok_clear |  |  | scifort_sparse_dok_lil_dok_clear |  | sparse_dok_lil.dok_clear |
| scifort_sparse_dok_lil_bridge | dok_delete |  |  | scifort_sparse_dok_lil_dok_delete |  | sparse_dok_lil.dok_delete |
| scifort_sparse_dok_lil_bridge | dok_eliminate_zeros |  |  | scifort_sparse_dok_lil_dok_eliminate_zeros |  | sparse_dok_lil.dok_eliminate_zeros |
| scifort_sparse_dok_lil_bridge | dok_empty |  |  | scifort_sparse_dok_lil_dok_empty |  | sparse_dok_lil.dok_empty |
| scifort_sparse_dok_lil_bridge | dok_from_coo |  |  | scifort_sparse_dok_lil_dok_from_coo |  | sparse_dok_lil.dok_from_coo |
| scifort_sparse_dok_lil_bridge | dok_from_csc |  |  | scifort_sparse_dok_lil_dok_from_csc |  | sparse_dok_lil.dok_from_csc |
| scifort_sparse_dok_lil_bridge | dok_from_csr |  |  | scifort_sparse_dok_lil_dok_from_csr |  | sparse_dok_lil.dok_from_csr |
| scifort_sparse_dok_lil_bridge | dok_from_dense |  |  | scifort_sparse_dok_lil_dok_from_dense |  | sparse_dok_lil.dok_from_dense |
| scifort_sparse_dok_lil_bridge | dok_from_lil |  |  | scifort_sparse_dok_lil_dok_from_lil |  | sparse_dok_lil.dok_from_lil |
| scifort_sparse_dok_lil_bridge | dok_get |  |  | scifort_sparse_dok_lil_dok_get |  | sparse_dok_lil.dok_get |
| scifort_sparse_dok_lil_bridge | dok_matvec |  |  | scifort_sparse_dok_lil_dok_matvec |  | sparse_dok_lil.dok_matvec |
| scifort_sparse_dok_lil_bridge | dok_nnz |  |  | scifort_sparse_dok_lil_dok_nnz |  | sparse_dok_lil.dok_nnz |
| scifort_sparse_dok_lil_bridge | dok_set |  |  | scifort_sparse_dok_lil_dok_set |  | sparse_dok_lil.dok_set |
| scifort_sparse_dok_lil_bridge | dok_to_coo |  |  | scifort_sparse_dok_lil_dok_to_coo |  | sparse_dok_lil.dok_to_coo |
| scifort_sparse_dok_lil_bridge | dok_to_csc |  |  | scifort_sparse_dok_lil_dok_to_csc |  | sparse_dok_lil.dok_to_csc |
| scifort_sparse_dok_lil_bridge | dok_to_csr |  |  | scifort_sparse_dok_lil_dok_to_csr |  | sparse_dok_lil.dok_to_csr |
| scifort_sparse_dok_lil_bridge | dok_to_dense |  |  | scifort_sparse_dok_lil_dok_to_dense |  | sparse_dok_lil.dok_to_dense |
| scifort_sparse_dok_lil_bridge | dok_transpose |  |  | scifort_sparse_dok_lil_dok_transpose |  | sparse_dok_lil.dok_transpose |
| scifort_sparse_dok_lil_bridge | lil_add |  |  | scifort_sparse_dok_lil_lil_add |  | sparse_dok_lil.lil_add |
| scifort_sparse_dok_lil_bridge | lil_clear |  |  | scifort_sparse_dok_lil_lil_clear |  | sparse_dok_lil.lil_clear |
| scifort_sparse_dok_lil_bridge | lil_delete |  |  | scifort_sparse_dok_lil_lil_delete |  | sparse_dok_lil.lil_delete |
| scifort_sparse_dok_lil_bridge | lil_eliminate_zeros |  |  | scifort_sparse_dok_lil_lil_eliminate_zeros |  | sparse_dok_lil.lil_eliminate_zeros |
| scifort_sparse_dok_lil_bridge | lil_empty |  |  | scifort_sparse_dok_lil_lil_empty |  | sparse_dok_lil.lil_empty |
| scifort_sparse_dok_lil_bridge | lil_from_coo |  |  | scifort_sparse_dok_lil_lil_from_coo |  | sparse_dok_lil.lil_from_coo |
| scifort_sparse_dok_lil_bridge | lil_from_csc |  |  | scifort_sparse_dok_lil_lil_from_csc |  | sparse_dok_lil.lil_from_csc |
| scifort_sparse_dok_lil_bridge | lil_from_csr |  |  | scifort_sparse_dok_lil_lil_from_csr |  | sparse_dok_lil.lil_from_csr |
| scifort_sparse_dok_lil_bridge | lil_from_dense |  |  | scifort_sparse_dok_lil_lil_from_dense |  | sparse_dok_lil.lil_from_dense |
| scifort_sparse_dok_lil_bridge | lil_from_dok |  |  | scifort_sparse_dok_lil_lil_from_dok |  | sparse_dok_lil.lil_from_dok |
| scifort_sparse_dok_lil_bridge | lil_get |  |  | scifort_sparse_dok_lil_lil_get |  | sparse_dok_lil.lil_get |
| scifort_sparse_dok_lil_bridge | lil_matvec |  |  | scifort_sparse_dok_lil_lil_matvec |  | sparse_dok_lil.lil_matvec |
| scifort_sparse_dok_lil_bridge | lil_nnz |  |  | scifort_sparse_dok_lil_lil_nnz |  | sparse_dok_lil.lil_nnz |
| scifort_sparse_dok_lil_bridge | lil_set |  |  | scifort_sparse_dok_lil_lil_set |  | sparse_dok_lil.lil_set |
| scifort_sparse_dok_lil_bridge | lil_to_coo |  |  | scifort_sparse_dok_lil_lil_to_coo |  | sparse_dok_lil.lil_to_coo |
| scifort_sparse_dok_lil_bridge | lil_to_csc |  |  | scifort_sparse_dok_lil_lil_to_csc |  | sparse_dok_lil.lil_to_csc |
| scifort_sparse_dok_lil_bridge | lil_to_csr |  |  | scifort_sparse_dok_lil_lil_to_csr |  | sparse_dok_lil.lil_to_csr |
| scifort_sparse_dok_lil_bridge | lil_to_dense |  |  | scifort_sparse_dok_lil_lil_to_dense |  | sparse_dok_lil.lil_to_dense |
| scifort_sparse_dok_lil_bridge | lil_transpose |  |  | scifort_sparse_dok_lil_lil_transpose |  | sparse_dok_lil.lil_transpose |
| scifort_sparse_dok_lil_bridge | valid_dok |  |  | scifort_sparse_dok_lil_valid_dok |  | sparse_dok_lil.valid_dok |
| scifort_sparse_dok_lil_bridge | valid_lil |  |  | scifort_sparse_dok_lil_valid_lil |  | sparse_dok_lil.valid_lil |
| scifort_sparse_fields_bridge | bsr_block_cols |  |  | scifort_sparse_fields_bsr_block_cols |  | sparse_fields.bsr_block_cols |
| scifort_sparse_fields_bridge | bsr_block_rows |  |  | scifort_sparse_fields_bsr_block_rows |  | sparse_fields.bsr_block_rows |
| scifort_sparse_fields_bridge | bsr_data |  |  | scifort_sparse_fields_bsr_data |  | sparse_fields.bsr_data |
| scifort_sparse_fields_bridge | bsr_from_fields |  |  | scifort_sparse_fields_bsr_from_fields |  | sparse_fields.bsr_from_fields |
| scifort_sparse_fields_bridge | bsr_indices |  |  | scifort_sparse_fields_bsr_indices |  | sparse_fields.bsr_indices |
| scifort_sparse_fields_bridge | bsr_indptr |  |  | scifort_sparse_fields_bsr_indptr |  | sparse_fields.bsr_indptr |
| scifort_sparse_fields_bridge | bsr_n_cols |  |  | scifort_sparse_fields_bsr_n_cols |  | sparse_fields.bsr_n_cols |
| scifort_sparse_fields_bridge | bsr_n_rows |  |  | scifort_sparse_fields_bsr_n_rows |  | sparse_fields.bsr_n_rows |
| scifort_sparse_fields_bridge | coo_nd_complex_coords |  |  | scifort_sparse_fields_coo_nd_complex_coords |  | sparse_fields.coo_nd_complex_coords |
| scifort_sparse_fields_bridge | coo_nd_complex_data |  |  | scifort_sparse_fields_coo_nd_complex_data |  | sparse_fields.coo_nd_complex_data |
| scifort_sparse_fields_bridge | coo_nd_complex_from_fields |  |  | scifort_sparse_fields_coo_nd_complex_from_fields |  | sparse_fields.coo_nd_complex_from_fields |
| scifort_sparse_fields_bridge | coo_nd_complex_shape |  |  | scifort_sparse_fields_coo_nd_complex_shape |  | sparse_fields.coo_nd_complex_shape |
| scifort_sparse_fields_bridge | csc_complex_data |  |  | scifort_sparse_fields_csc_complex_data |  | sparse_fields.csc_complex_data |
| scifort_sparse_fields_bridge | csc_complex_from_fields |  |  | scifort_sparse_fields_csc_complex_from_fields |  | sparse_fields.csc_complex_from_fields |
| scifort_sparse_fields_bridge | csc_complex_indices |  |  | scifort_sparse_fields_csc_complex_indices |  | sparse_fields.csc_complex_indices |
| scifort_sparse_fields_bridge | csc_complex_indptr |  |  | scifort_sparse_fields_csc_complex_indptr |  | sparse_fields.csc_complex_indptr |
| scifort_sparse_fields_bridge | csc_complex_n_cols |  |  | scifort_sparse_fields_csc_complex_n_cols |  | sparse_fields.csc_complex_n_cols |
| scifort_sparse_fields_bridge | csc_complex_n_rows |  |  | scifort_sparse_fields_csc_complex_n_rows |  | sparse_fields.csc_complex_n_rows |
| scifort_sparse_fields_bridge | csc_data |  |  | scifort_sparse_fields_csc_data |  | sparse_fields.csc_data |
| scifort_sparse_fields_bridge | csc_from_fields |  |  | scifort_sparse_fields_csc_from_fields |  | sparse_fields.csc_from_fields |
| scifort_sparse_fields_bridge | csc_indices |  |  | scifort_sparse_fields_csc_indices |  | sparse_fields.csc_indices |
| scifort_sparse_fields_bridge | csc_indptr |  |  | scifort_sparse_fields_csc_indptr |  | sparse_fields.csc_indptr |
| scifort_sparse_fields_bridge | csc_n_cols |  |  | scifort_sparse_fields_csc_n_cols |  | sparse_fields.csc_n_cols |
| scifort_sparse_fields_bridge | csc_n_rows |  |  | scifort_sparse_fields_csc_n_rows |  | sparse_fields.csc_n_rows |
| scifort_sparse_fields_bridge | csr_complex_data |  |  | scifort_sparse_fields_csr_complex_data |  | sparse_fields.csr_complex_data |
| scifort_sparse_fields_bridge | csr_complex_from_fields |  |  | scifort_sparse_fields_csr_complex_from_fields |  | sparse_fields.csr_complex_from_fields |
| scifort_sparse_fields_bridge | csr_complex_indices |  |  | scifort_sparse_fields_csr_complex_indices |  | sparse_fields.csr_complex_indices |
| scifort_sparse_fields_bridge | csr_complex_indptr |  |  | scifort_sparse_fields_csr_complex_indptr |  | sparse_fields.csr_complex_indptr |
| scifort_sparse_fields_bridge | csr_complex_n_cols |  |  | scifort_sparse_fields_csr_complex_n_cols |  | sparse_fields.csr_complex_n_cols |
| scifort_sparse_fields_bridge | csr_complex_n_rows |  |  | scifort_sparse_fields_csr_complex_n_rows |  | sparse_fields.csr_complex_n_rows |
| scifort_sparse_fields_bridge | csr_data |  |  | scifort_sparse_fields_csr_data |  | sparse_fields.csr_data |
| scifort_sparse_fields_bridge | csr_from_fields |  |  | scifort_sparse_fields_csr_from_fields |  | sparse_fields.csr_from_fields |
| scifort_sparse_fields_bridge | csr_indices |  |  | scifort_sparse_fields_csr_indices |  | sparse_fields.csr_indices |
| scifort_sparse_fields_bridge | csr_indptr |  |  | scifort_sparse_fields_csr_indptr |  | sparse_fields.csr_indptr |
| scifort_sparse_fields_bridge | csr_n_cols |  |  | scifort_sparse_fields_csr_n_cols |  | sparse_fields.csr_n_cols |
| scifort_sparse_fields_bridge | csr_n_rows |  |  | scifort_sparse_fields_csr_n_rows |  | sparse_fields.csr_n_rows |
| scifort_sparse_fields_bridge | dia_data |  |  | scifort_sparse_fields_dia_data |  | sparse_fields.dia_data |
| scifort_sparse_fields_bridge | dia_from_fields |  |  | scifort_sparse_fields_dia_from_fields |  | sparse_fields.dia_from_fields |
| scifort_sparse_fields_bridge | dia_n_cols |  |  | scifort_sparse_fields_dia_n_cols |  | sparse_fields.dia_n_cols |
| scifort_sparse_fields_bridge | dia_n_rows |  |  | scifort_sparse_fields_dia_n_rows |  | sparse_fields.dia_n_rows |
| scifort_sparse_fields_bridge | dia_offsets |  |  | scifort_sparse_fields_dia_offsets |  | sparse_fields.dia_offsets |
| scifort_sparse_laplacian_nd_bridge | laplacian_nd |  |  | scifort_sparse_laplacian_nd_laplacian_nd |  | sparse_laplacian_nd.laplacian_nd |
| scifort_sparse_laplacian_nd_bridge | laplacian_nd_eigenvalues |  |  | scifort_sparse_laplacian_nd_laplacian_nd_eigenvalues |  | sparse_laplacian_nd.laplacian_nd_eigenvalues |
| scifort_sparse_laplacian_nd_bridge | laplacian_nd_eigenvectors |  |  | scifort_sparse_laplacian_nd_laplacian_nd_eigenvectors |  | sparse_laplacian_nd.laplacian_nd_eigenvectors |
| scifort_sparse_laplacian_nd_bridge | laplacian_nd_matmat |  |  | scifort_sparse_laplacian_nd_laplacian_nd_matmat |  | sparse_laplacian_nd.laplacian_nd_matmat |
| scifort_sparse_laplacian_nd_bridge | laplacian_nd_matvec |  |  | scifort_sparse_laplacian_nd_laplacian_nd_matvec |  | sparse_laplacian_nd.laplacian_nd_matvec |
| scifort_sparse_laplacian_nd_bridge | laplacian_nd_shape |  |  | scifort_sparse_laplacian_nd_laplacian_nd_shape |  | sparse_laplacian_nd.laplacian_nd_shape |
| scifort_sparse_laplacian_nd_bridge | laplacian_nd_tocsr |  |  | scifort_sparse_laplacian_nd_laplacian_nd_tocsr |  | sparse_laplacian_nd.laplacian_nd_tocsr |
| scifort_sparse_laplacian_nd_bridge | valid_laplacian_nd |  |  | scifort_sparse_laplacian_nd_valid_laplacian_nd |  | sparse_laplacian_nd.valid_laplacian_nd |
| scifort_sparse_ownership | bool_count_create |  |  | scifort_sparse_bool_count_create |  | sparse_ownership.bool_count_create |
| scifort_sparse_ownership | bool_count_destroy |  |  | scifort_sparse_bool_count_destroy |  | sparse_ownership.bool_count_destroy |
| scifort_sparse_ownership | bool_mask_create |  |  | scifort_sparse_bool_mask_create |  | sparse_ownership.bool_mask_create |
| scifort_sparse_ownership | bool_mask_destroy |  |  | scifort_sparse_bool_mask_destroy |  | sparse_ownership.bool_mask_destroy |
| scifort_sparse_ownership | bsr_create |  |  | scifort_sparse_bsr_create |  | sparse_ownership.bsr_create |
| scifort_sparse_ownership | bsr_destroy |  |  | scifort_sparse_bsr_destroy |  | sparse_ownership.bsr_destroy |
| scifort_sparse_ownership | coo_create |  |  | scifort_sparse_coo_create |  | sparse_ownership.coo_create |
| scifort_sparse_ownership | coo_destroy |  |  | scifort_sparse_coo_destroy |  | sparse_ownership.coo_destroy |
| scifort_sparse_ownership | coo_nd_complex_create |  |  | scifort_sparse_coo_nd_complex_create |  | sparse_ownership.coo_nd_complex_create |
| scifort_sparse_ownership | coo_nd_complex_destroy |  |  | scifort_sparse_coo_nd_complex_destroy |  | sparse_ownership.coo_nd_complex_destroy |
| scifort_sparse_ownership | coo_nd_create |  |  | scifort_sparse_coo_nd_create |  | sparse_ownership.coo_nd_create |
| scifort_sparse_ownership | coo_nd_destroy |  |  | scifort_sparse_coo_nd_destroy |  | sparse_ownership.coo_nd_destroy |
| scifort_sparse_ownership | coo_selector_create |  |  | scifort_sparse_coo_selector_create |  | sparse_ownership.coo_selector_create |
| scifort_sparse_ownership | coo_selector_destroy |  |  | scifort_sparse_coo_selector_destroy |  | sparse_ownership.coo_selector_destroy |
| scifort_sparse_ownership | csc_complex_create |  |  | scifort_sparse_csc_complex_create |  | sparse_ownership.csc_complex_create |
| scifort_sparse_ownership | csc_complex_destroy |  |  | scifort_sparse_csc_complex_destroy |  | sparse_ownership.csc_complex_destroy |
| scifort_sparse_ownership | csc_create |  |  | scifort_sparse_csc_create |  | sparse_ownership.csc_create |
| scifort_sparse_ownership | csc_destroy |  |  | scifort_sparse_csc_destroy |  | sparse_ownership.csc_destroy |
| scifort_sparse_ownership | csr_complex_create |  |  | scifort_sparse_csr_complex_create |  | sparse_ownership.csr_complex_create |
| scifort_sparse_ownership | csr_complex_destroy |  |  | scifort_sparse_csr_complex_destroy |  | sparse_ownership.csr_complex_destroy |
| scifort_sparse_ownership | csr_create |  |  | scifort_sparse_csr_create |  | sparse_ownership.csr_create |
| scifort_sparse_ownership | csr_destroy |  |  | scifort_sparse_csr_destroy |  | sparse_ownership.csr_destroy |
| scifort_sparse_ownership | dia_create |  |  | scifort_sparse_dia_create |  | sparse_ownership.dia_create |
| scifort_sparse_ownership | dia_destroy |  |  | scifort_sparse_dia_destroy |  | sparse_ownership.dia_destroy |
| scifort_sparse_ownership | diagonal_create |  |  | scifort_sparse_diagonal_create |  | sparse_ownership.diagonal_create |
| scifort_sparse_ownership | diagonal_destroy |  |  | scifort_sparse_diagonal_destroy |  | sparse_ownership.diagonal_destroy |
| scifort_sparse_ownership | dok_create |  |  | scifort_sparse_dok_create |  | sparse_ownership.dok_create |
| scifort_sparse_ownership | dok_destroy |  |  | scifort_sparse_dok_destroy |  | sparse_ownership.dok_destroy |
| scifort_sparse_ownership | fb_owned_box_bool_count |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_bool_mask |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_bsr |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_coo |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_coo_nd |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_coo_nd_complex |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_coo_selector |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_csc |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_csc_complex |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_csr |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_csr_complex |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_dia |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_diagonal |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_dok |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_laplacian |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_box_lil |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_bool_count |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_bool_mask |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_bsr |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_coo |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_coo_nd |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_coo_nd_complex |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_coo_selector |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_csc |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_csc_complex |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_csr |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_csr_complex |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_dia |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_diagonal |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_dok |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_laplacian |  |  |  |  |  |
| scifort_sparse_ownership | fb_owned_type_lil |  |  |  |  |  |
| scifort_sparse_ownership | laplacian_create |  |  | scifort_sparse_laplacian_create |  | sparse_ownership.laplacian_create |
| scifort_sparse_ownership | laplacian_destroy |  |  | scifort_sparse_laplacian_destroy |  | sparse_ownership.laplacian_destroy |
| scifort_sparse_ownership | lil_create |  |  | scifort_sparse_lil_create |  | sparse_ownership.lil_create |
| scifort_sparse_ownership | lil_destroy |  |  | scifort_sparse_lil_destroy |  | sparse_ownership.lil_destroy |
| scifort_sparse_storage_fields_bridge | bool_count_coords |  |  | scifort_sparse_storage_fields_bool_count_coords |  | sparse_storage_fields.bool_count_coords |
| scifort_sparse_storage_fields_bridge | bool_count_default_count |  |  | scifort_sparse_storage_fields_bool_count_default_count |  | sparse_storage_fields.bool_count_default_count |
| scifort_sparse_storage_fields_bridge | bool_count_from_fields |  |  | scifort_sparse_storage_fields_bool_count_from_fields |  | sparse_storage_fields.bool_count_from_fields |
| scifort_sparse_storage_fields_bridge | bool_count_shape |  |  | scifort_sparse_storage_fields_bool_count_shape |  | sparse_storage_fields.bool_count_shape |
| scifort_sparse_storage_fields_bridge | bool_count_values |  |  | scifort_sparse_storage_fields_bool_count_values |  | sparse_storage_fields.bool_count_values |
| scifort_sparse_storage_fields_bridge | bool_mask_coords |  |  | scifort_sparse_storage_fields_bool_mask_coords |  | sparse_storage_fields.bool_mask_coords |
| scifort_sparse_storage_fields_bridge | bool_mask_default_value |  |  | scifort_sparse_storage_fields_bool_mask_default_value |  | sparse_storage_fields.bool_mask_default_value |
| scifort_sparse_storage_fields_bridge | bool_mask_from_fields |  |  | scifort_sparse_storage_fields_bool_mask_from_fields |  | sparse_storage_fields.bool_mask_from_fields |
| scifort_sparse_storage_fields_bridge | bool_mask_shape |  |  | scifort_sparse_storage_fields_bool_mask_shape |  | sparse_storage_fields.bool_mask_shape |
| scifort_sparse_storage_fields_bridge | diagonal_from_fields |  |  | scifort_sparse_storage_fields_diagonal_from_fields |  | sparse_storage_fields.diagonal_from_fields |
| scifort_sparse_storage_fields_bridge | diagonal_values |  |  | scifort_sparse_storage_fields_diagonal_values |  | sparse_storage_fields.diagonal_values |
| scifort_sparse_storage_fields_bridge | dok_n_cols |  |  | scifort_sparse_storage_fields_dok_n_cols |  | sparse_storage_fields.dok_n_cols |
| scifort_sparse_storage_fields_bridge | dok_n_rows |  |  | scifort_sparse_storage_fields_dok_n_rows |  | sparse_storage_fields.dok_n_rows |
| scifort_sparse_storage_fields_bridge | lil_n_cols |  |  | scifort_sparse_storage_fields_lil_n_cols |  | sparse_storage_fields.lil_n_cols |
| scifort_sparse_storage_fields_bridge | lil_n_rows |  |  | scifort_sparse_storage_fields_lil_n_rows |  | sparse_storage_fields.lil_n_rows |
| scifort_spatial_distance_bridge | cdist |  |  | scifort_spatial_distance_cdist |  | spatial_distance.cdist |
| scifort_spatial_distance_bridge | pdist |  |  | scifort_spatial_distance_pdist |  | spatial_distance.pdist |
| scifort_spatial_distance_bridge | point_distance |  |  | scifort_spatial_distance_point_distance |  | spatial_distance.point_distance |
| scifort_spatial_distance_bridge | squareform_to_matrix |  |  | scifort_spatial_distance_squareform_to_matrix |  | spatial_distance.squareform_to_matrix |
| scifort_spatial_distance_bridge | squareform_to_vector |  |  | scifort_spatial_distance_squareform_to_vector |  | spatial_distance.squareform_to_vector |
| scifort_spatial_geometry_ownership | fb_owned_box_halfspace |  |  |  |  |  |
| scifort_spatial_geometry_ownership | fb_owned_box_hull |  |  |  |  |  |
| scifort_spatial_geometry_ownership | fb_owned_box_kdtree |  |  |  |  |  |
| scifort_spatial_geometry_ownership | fb_owned_box_voronoi |  |  |  |  |  |
| scifort_spatial_geometry_ownership | fb_owned_type_halfspace |  |  |  |  |  |
| scifort_spatial_geometry_ownership | fb_owned_type_hull |  |  |  |  |  |
| scifort_spatial_geometry_ownership | fb_owned_type_kdtree |  |  |  |  |  |
| scifort_spatial_geometry_ownership | fb_owned_type_voronoi |  |  |  |  |  |
| scifort_spatial_geometry_ownership | halfspace_create |  |  | scifort_spatial_halfspace_create |  | spatial_geometry_ownership.halfspace_create |
| scifort_spatial_geometry_ownership | halfspace_destroy |  |  | scifort_spatial_halfspace_destroy |  | spatial_geometry_ownership.halfspace_destroy |
| scifort_spatial_geometry_ownership | hull_create |  |  | scifort_spatial_hull_create |  | spatial_geometry_ownership.hull_create |
| scifort_spatial_geometry_ownership | hull_destroy |  |  | scifort_spatial_hull_destroy |  | spatial_geometry_ownership.hull_destroy |
| scifort_spatial_geometry_ownership | kdtree_create |  |  | scifort_spatial_kdtree_create |  | spatial_geometry_ownership.kdtree_create |
| scifort_spatial_geometry_ownership | kdtree_destroy |  |  | scifort_spatial_kdtree_destroy |  | spatial_geometry_ownership.kdtree_destroy |
| scifort_spatial_geometry_ownership | voronoi_create |  |  | scifort_spatial_voronoi_create |  | spatial_geometry_ownership.voronoi_create |
| scifort_spatial_geometry_ownership | voronoi_destroy |  |  | scifort_spatial_voronoi_destroy |  | spatial_geometry_ownership.voronoi_destroy |
| scifort_spatial_halfspace_bridge | from_halfspaces |  |  | scifort_spatial_halfspace_from_halfspaces |  | spatial_halfspace.from_halfspaces |
| scifort_spatial_halfspace_bridge | get_dual_area |  |  | scifort_spatial_halfspace_get_dual_area |  | spatial_halfspace.get_dual_area |
| scifort_spatial_halfspace_bridge | get_dual_equations |  |  | scifort_spatial_halfspace_get_dual_equations |  | spatial_halfspace.get_dual_equations |
| scifort_spatial_halfspace_bridge | get_dual_facets |  |  | scifort_spatial_halfspace_get_dual_facets |  | spatial_halfspace.get_dual_facets |
| scifort_spatial_halfspace_bridge | get_dual_points |  |  | scifort_spatial_halfspace_get_dual_points |  | spatial_halfspace.get_dual_points |
| scifort_spatial_halfspace_bridge | get_dual_vertices |  |  | scifort_spatial_halfspace_get_dual_vertices |  | spatial_halfspace.get_dual_vertices |
| scifort_spatial_halfspace_bridge | get_dual_volume |  |  | scifort_spatial_halfspace_get_dual_volume |  | spatial_halfspace.get_dual_volume |
| scifort_spatial_halfspace_bridge | get_halfspaces |  |  | scifort_spatial_halfspace_get_halfspaces |  | spatial_halfspace.get_halfspaces |
| scifort_spatial_halfspace_bridge | get_interior_point |  |  | scifort_spatial_halfspace_get_interior_point |  | spatial_halfspace.get_interior_point |
| scifort_spatial_halfspace_bridge | get_intersections |  |  | scifort_spatial_halfspace_get_intersections |  | spatial_halfspace.get_intersections |
| scifort_spatial_halfspace_bridge | get_status |  |  | scifort_spatial_halfspace_get_status |  | spatial_halfspace.get_status |
| scifort_spatial_halfspace_bridge | valid |  |  | scifort_spatial_halfspace_valid |  | spatial_halfspace.valid |
| scifort_spatial_hausdorff_bridge | directed_hausdorff |  |  | scifort_spatial_hausdorff_directed_hausdorff |  | spatial_hausdorff.directed_hausdorff |
| scifort_spatial_hausdorff_bridge | hausdorff_distance |  |  | scifort_spatial_hausdorff_hausdorff_distance |  | spatial_hausdorff.hausdorff_distance |
| scifort_spatial_hull_bridge | from_points |  |  | scifort_spatial_hull_from_points |  | spatial_hull.from_points |
| scifort_spatial_hull_bridge | get_area |  |  | scifort_spatial_hull_get_area |  | spatial_hull.get_area |
| scifort_spatial_hull_bridge | get_equations |  |  | scifort_spatial_hull_get_equations |  | spatial_hull.get_equations |
| scifort_spatial_hull_bridge | get_neighbors |  |  | scifort_spatial_hull_get_neighbors |  | spatial_hull.get_neighbors |
| scifort_spatial_hull_bridge | get_points |  |  | scifort_spatial_hull_get_points |  | spatial_hull.get_points |
| scifort_spatial_hull_bridge | get_simplices |  |  | scifort_spatial_hull_get_simplices |  | spatial_hull.get_simplices |
| scifort_spatial_hull_bridge | get_status |  |  | scifort_spatial_hull_get_status |  | spatial_hull.get_status |
| scifort_spatial_hull_bridge | get_vertices |  |  | scifort_spatial_hull_get_vertices |  | spatial_hull.get_vertices |
| scifort_spatial_hull_bridge | get_volume |  |  | scifort_spatial_hull_get_volume |  | spatial_hull.get_volume |
| scifort_spatial_hull_bridge | valid |  |  | scifort_spatial_hull_valid |  | spatial_hull.valid |
| scifort_spatial_kdtree_bridge | count_neighbors_radii |  |  | scifort_spatial_kdtree_count_neighbors_radii |  | spatial_kdtree.count_neighbors_radii |
| scifort_spatial_kdtree_bridge | count_neighbors_scalar |  |  | scifort_spatial_kdtree_count_neighbors_scalar |  | spatial_kdtree.count_neighbors_scalar |
| scifort_spatial_kdtree_bridge | from_points |  |  | scifort_spatial_kdtree_from_points |  | spatial_kdtree.from_points |
| scifort_spatial_kdtree_bridge | from_points_scalar_box |  |  | scifort_spatial_kdtree_from_points_scalar_box |  | spatial_kdtree.from_points_scalar_box |
| scifort_spatial_kdtree_bridge | get_dimensions |  |  | scifort_spatial_kdtree_get_dimensions |  | spatial_kdtree.get_dimensions |
| scifort_spatial_kdtree_bridge | get_size |  |  | scifort_spatial_kdtree_get_size |  | spatial_kdtree.get_size |
| scifort_spatial_kdtree_bridge | nearest |  |  | scifort_spatial_kdtree_nearest |  | spatial_kdtree.nearest |
| scifort_spatial_kdtree_bridge | query |  |  | scifort_spatial_kdtree_query |  | spatial_kdtree.query |
| scifort_spatial_kdtree_bridge | query_ball_point |  |  | scifort_spatial_kdtree_query_ball_point |  | spatial_kdtree.query_ball_point |
| scifort_spatial_kdtree_bridge | query_ball_tree |  |  | scifort_spatial_kdtree_query_ball_tree |  | spatial_kdtree.query_ball_tree |
| scifort_spatial_kdtree_bridge | query_distances |  |  | scifort_spatial_kdtree_query_distances |  | spatial_kdtree.query_distances |
| scifort_spatial_kdtree_bridge | query_indices |  |  | scifort_spatial_kdtree_query_indices |  | spatial_kdtree.query_indices |
| scifort_spatial_kdtree_bridge | query_pairs |  |  | scifort_spatial_kdtree_query_pairs |  | spatial_kdtree.query_pairs |
| scifort_spatial_kdtree_bridge | query_squared |  |  | scifort_spatial_kdtree_query_squared |  | spatial_kdtree.query_squared |
| scifort_spatial_kdtree_bridge | sparse_distance_matrix |  |  | scifort_spatial_kdtree_sparse_distance_matrix |  | spatial_kdtree.sparse_distance_matrix |
| scifort_spatial_kdtree_bridge | valid |  |  | scifort_spatial_kdtree_valid |  | spatial_kdtree.valid |
| scifort_spatial_kdtree_bridge | weighted_count_neighbors_radii |  |  | scifort_spatial_kdtree_weighted_count_neighbors_radii |  | spatial_kdtree.weighted_count_neighbors_radii |
| scifort_spatial_kdtree_bridge | weighted_count_neighbors_scalar |  |  | scifort_spatial_kdtree_weighted_count_neighbors_scalar |  | spatial_kdtree.weighted_count_neighbors_scalar |
| scifort_spatial_procrustes_bridge | orthogonal_procrustes |  |  | scifort_spatial_procrustes_orthogonal_procrustes |  | spatial_procrustes.orthogonal_procrustes |
| scifort_spatial_procrustes_bridge | procrustes |  |  | scifort_spatial_procrustes_procrustes |  | spatial_procrustes.procrustes |
| scifort_spatial_rigid_bridge | apply_points |  |  | scifort_spatial_rigid_apply_points |  | spatial_rigid.apply_points |
| scifort_spatial_rigid_bridge | apply_vector |  |  | scifort_spatial_rigid_apply_vector |  | spatial_rigid.apply_vector |
| scifort_spatial_rigid_bridge | as_dual_quat |  |  | scifort_spatial_rigid_as_dual_quat |  | spatial_rigid.as_dual_quat |
| scifort_spatial_rigid_bridge | as_exp_coords |  |  | scifort_spatial_rigid_as_exp_coords |  | spatial_rigid.as_exp_coords |
| scifort_spatial_rigid_bridge | as_matrix |  |  | scifort_spatial_rigid_as_matrix |  | spatial_rigid.as_matrix |
| scifort_spatial_rigid_bridge | compose |  |  | scifort_spatial_rigid_compose |  | spatial_rigid.compose |
| scifort_spatial_rigid_bridge | from_components |  |  | scifort_spatial_rigid_from_components |  | spatial_rigid.from_components |
| scifort_spatial_rigid_bridge | from_dual_quat |  |  | scifort_spatial_rigid_from_dual_quat |  | spatial_rigid.from_dual_quat |
| scifort_spatial_rigid_bridge | from_exp_coords |  |  | scifort_spatial_rigid_from_exp_coords |  | spatial_rigid.from_exp_coords |
| scifort_spatial_rigid_bridge | from_matrix |  |  | scifort_spatial_rigid_from_matrix |  | spatial_rigid.from_matrix |
| scifort_spatial_rigid_bridge | from_rotation |  |  | scifort_spatial_rigid_from_rotation |  | spatial_rigid.from_rotation |
| scifort_spatial_rigid_bridge | from_translation |  |  | scifort_spatial_rigid_from_translation |  | spatial_rigid.from_translation |
| scifort_spatial_rigid_bridge | identity |  |  | scifort_spatial_rigid_identity |  | spatial_rigid.identity |
| scifort_spatial_rigid_bridge | inverse |  |  | scifort_spatial_rigid_inverse |  | spatial_rigid.inverse |
| scifort_spatial_rigid_bridge | power |  |  | scifort_spatial_rigid_power |  | spatial_rigid.power |
| scifort_spatial_rigid_bridge | rotation |  |  | scifort_spatial_rigid_rotation |  | spatial_rigid.rotation |
| scifort_spatial_rigid_bridge | translation |  |  | scifort_spatial_rigid_translation |  | spatial_rigid.translation |
| scifort_spatial_rigid_bridge | valid |  |  | scifort_spatial_rigid_valid |  | spatial_rigid.valid |
| scifort_spatial_rigid_grid_bridge | apply_grid_points |  |  | scifort_spatial_rigid_grid_apply_grid_points |  | spatial_rigid_grid.apply_grid_points |
| scifort_spatial_rigid_grid_bridge | apply_points |  |  | scifort_spatial_rigid_grid_apply_points |  | spatial_rigid_grid.apply_points |
| scifort_spatial_rigid_grid_bridge | apply_vector |  |  | scifort_spatial_rigid_grid_apply_vector |  | spatial_rigid_grid.apply_vector |
| scifort_spatial_rigid_grid_bridge | as_dual_quat |  |  | scifort_spatial_rigid_grid_as_dual_quat |  | spatial_rigid_grid.as_dual_quat |
| scifort_spatial_rigid_grid_bridge | as_exp_coords |  |  | scifort_spatial_rigid_grid_as_exp_coords |  | spatial_rigid_grid.as_exp_coords |
| scifort_spatial_rigid_grid_bridge | as_matrix |  |  | scifort_spatial_rigid_grid_as_matrix |  | spatial_rigid_grid.as_matrix |
| scifort_spatial_rigid_grid_bridge | at |  |  | scifort_spatial_rigid_grid_at |  | spatial_rigid_grid.at |
| scifort_spatial_rigid_grid_bridge | column |  |  | scifort_spatial_rigid_grid_column |  | spatial_rigid_grid.column |
| scifort_spatial_rigid_grid_bridge | compose_grid |  |  | scifort_spatial_rigid_grid_compose_grid |  | spatial_rigid_grid.compose_grid |
| scifort_spatial_rigid_grid_bridge | compose_single |  |  | scifort_spatial_rigid_grid_compose_single |  | spatial_rigid_grid.compose_single |
| scifort_spatial_rigid_grid_bridge | compose_stack |  |  | scifort_spatial_rigid_grid_compose_stack |  | spatial_rigid_grid.compose_stack |
| scifort_spatial_rigid_grid_bridge | from_components_array |  |  | scifort_spatial_rigid_grid_from_components_array |  | spatial_rigid_grid.from_components_array |
| scifort_spatial_rigid_grid_bridge | from_components_rotation_grid |  |  | scifort_spatial_rigid_grid_from_components_rotation_grid |  | spatial_rigid_grid.from_components_rotation_grid |
| scifort_spatial_rigid_grid_bridge | from_dual_quat |  |  | scifort_spatial_rigid_grid_from_dual_quat |  | spatial_rigid_grid.from_dual_quat |
| scifort_spatial_rigid_grid_bridge | from_exp_coords |  |  | scifort_spatial_rigid_grid_from_exp_coords |  | spatial_rigid_grid.from_exp_coords |
| scifort_spatial_rigid_grid_bridge | from_matrix |  |  | scifort_spatial_rigid_grid_from_matrix |  | spatial_rigid_grid.from_matrix |
| scifort_spatial_rigid_grid_bridge | from_rotation |  |  | scifort_spatial_rigid_grid_from_rotation |  | spatial_rigid_grid.from_rotation |
| scifort_spatial_rigid_grid_bridge | from_transforms |  |  | scifort_spatial_rigid_grid_from_transforms |  | spatial_rigid_grid.from_transforms |
| scifort_spatial_rigid_grid_bridge | from_translation |  |  | scifort_spatial_rigid_grid_from_translation |  | spatial_rigid_grid.from_translation |
| scifort_spatial_rigid_grid_bridge | get_shape |  |  | scifort_spatial_rigid_grid_get_shape |  | spatial_rigid_grid.get_shape |
| scifort_spatial_rigid_grid_bridge | identity |  |  | scifort_spatial_rigid_grid_identity |  | spatial_rigid_grid.identity |
| scifort_spatial_rigid_grid_bridge | inverse |  |  | scifort_spatial_rigid_grid_inverse |  | spatial_rigid_grid.inverse |
| scifort_spatial_rigid_grid_bridge | mean |  |  | scifort_spatial_rigid_grid_mean |  | spatial_rigid_grid.mean |
| scifort_spatial_rigid_grid_bridge | mean_axis |  |  | scifort_spatial_rigid_grid_mean_axis |  | spatial_rigid_grid.mean_axis |
| scifort_spatial_rigid_grid_bridge | power |  |  | scifort_spatial_rigid_grid_power |  | spatial_rigid_grid.power |
| scifort_spatial_rigid_grid_bridge | row |  |  | scifort_spatial_rigid_grid_row |  | spatial_rigid_grid.row |
| scifort_spatial_rigid_grid_bridge | translation |  |  | scifort_spatial_rigid_grid_translation |  | spatial_rigid_grid.translation |
| scifort_spatial_rigid_grid_bridge | valid |  |  | scifort_spatial_rigid_grid_valid |  | spatial_rigid_grid.valid |
| scifort_spatial_rigid_nd_bridge | apply |  |  | scifort_spatial_rigid_nd_apply |  | spatial_rigid_nd.apply |
| scifort_spatial_rigid_nd_bridge | as_dual_quat |  |  | scifort_spatial_rigid_nd_as_dual_quat |  | spatial_rigid_nd.as_dual_quat |
| scifort_spatial_rigid_nd_bridge | as_exp_coords |  |  | scifort_spatial_rigid_nd_as_exp_coords |  | spatial_rigid_nd.as_exp_coords |
| scifort_spatial_rigid_nd_bridge | as_matrix |  |  | scifort_spatial_rigid_nd_as_matrix |  | spatial_rigid_nd.as_matrix |
| scifort_spatial_rigid_nd_bridge | at |  |  | scifort_spatial_rigid_nd_at |  | spatial_rigid_nd.at |
| scifort_spatial_rigid_nd_bridge | compose |  |  | scifort_spatial_rigid_nd_compose |  | spatial_rigid_nd.compose |
| scifort_spatial_rigid_nd_bridge | from_components |  |  | scifort_spatial_rigid_nd_from_components |  | spatial_rigid_nd.from_components |
| scifort_spatial_rigid_nd_bridge | from_dual_quat |  |  | scifort_spatial_rigid_nd_from_dual_quat |  | spatial_rigid_nd.from_dual_quat |
| scifort_spatial_rigid_nd_bridge | from_exp_coords |  |  | scifort_spatial_rigid_nd_from_exp_coords |  | spatial_rigid_nd.from_exp_coords |
| scifort_spatial_rigid_nd_bridge | from_matrix |  |  | scifort_spatial_rigid_nd_from_matrix |  | spatial_rigid_nd.from_matrix |
| scifort_spatial_rigid_nd_bridge | from_transforms |  |  | scifort_spatial_rigid_nd_from_transforms |  | spatial_rigid_nd.from_transforms |
| scifort_spatial_rigid_nd_bridge | get_shape |  |  | scifort_spatial_rigid_nd_get_shape |  | spatial_rigid_nd.get_shape |
| scifort_spatial_rigid_nd_bridge | get_size |  |  | scifort_spatial_rigid_nd_size |  | spatial_rigid_nd.get_size |
| scifort_spatial_rigid_nd_bridge | identity |  |  | scifort_spatial_rigid_nd_identity |  | spatial_rigid_nd.identity |
| scifort_spatial_rigid_nd_bridge | inverse |  |  | scifort_spatial_rigid_nd_inverse |  | spatial_rigid_nd.inverse |
| scifort_spatial_rigid_nd_bridge | power |  |  | scifort_spatial_rigid_nd_power |  | spatial_rigid_nd.power |
| scifort_spatial_rigid_nd_bridge | translation |  |  | scifort_spatial_rigid_nd_translation |  | spatial_rigid_nd.translation |
| scifort_spatial_rigid_nd_bridge | valid |  |  | scifort_spatial_rigid_nd_valid |  | spatial_rigid_nd.valid |
| scifort_spatial_rigid_stack_bridge | apply_points |  |  | scifort_spatial_rigid_stack_apply_points |  | spatial_rigid_stack.apply_points |
| scifort_spatial_rigid_stack_bridge | apply_vector |  |  | scifort_spatial_rigid_stack_apply_vector |  | spatial_rigid_stack.apply_vector |
| scifort_spatial_rigid_stack_bridge | as_dual_quat |  |  | scifort_spatial_rigid_stack_as_dual_quat |  | spatial_rigid_stack.as_dual_quat |
| scifort_spatial_rigid_stack_bridge | as_exp_coords |  |  | scifort_spatial_rigid_stack_as_exp_coords |  | spatial_rigid_stack.as_exp_coords |
| scifort_spatial_rigid_stack_bridge | as_matrix |  |  | scifort_spatial_rigid_stack_as_matrix |  | spatial_rigid_stack.as_matrix |
| scifort_spatial_rigid_stack_bridge | at |  |  | scifort_spatial_rigid_stack_at |  | spatial_rigid_stack.at |
| scifort_spatial_rigid_stack_bridge | compose_single |  |  | scifort_spatial_rigid_stack_compose_single |  | spatial_rigid_stack.compose_single |
| scifort_spatial_rigid_stack_bridge | compose_stack |  |  | scifort_spatial_rigid_stack_compose_stack |  | spatial_rigid_stack.compose_stack |
| scifort_spatial_rigid_stack_bridge | from_components |  |  | scifort_spatial_rigid_stack_from_components |  | spatial_rigid_stack.from_components |
| scifort_spatial_rigid_stack_bridge | from_dual_quat |  |  | scifort_spatial_rigid_stack_from_dual_quat |  | spatial_rigid_stack.from_dual_quat |
| scifort_spatial_rigid_stack_bridge | from_exp_coords |  |  | scifort_spatial_rigid_stack_from_exp_coords |  | spatial_rigid_stack.from_exp_coords |
| scifort_spatial_rigid_stack_bridge | from_matrix |  |  | scifort_spatial_rigid_stack_from_matrix |  | spatial_rigid_stack.from_matrix |
| scifort_spatial_rigid_stack_bridge | get_size |  |  | scifort_spatial_rigid_stack_size |  | spatial_rigid_stack.get_size |
| scifort_spatial_rigid_stack_bridge | inverse |  |  | scifort_spatial_rigid_stack_inverse |  | spatial_rigid_stack.inverse |
| scifort_spatial_rigid_stack_bridge | mean |  |  | scifort_spatial_rigid_stack_mean |  | spatial_rigid_stack.mean |
| scifort_spatial_rigid_stack_bridge | power |  |  | scifort_spatial_rigid_stack_power |  | spatial_rigid_stack.power |
| scifort_spatial_rigid_stack_bridge | translation |  |  | scifort_spatial_rigid_stack_translation |  | spatial_rigid_stack.translation |
| scifort_spatial_rigid_stack_bridge | valid |  |  | scifort_spatial_rigid_stack_valid |  | spatial_rigid_stack.valid |
| scifort_spatial_rotation_bridge | align_vectors |  |  | scifort_spatial_rotation_align_vectors |  | spatial_rotation.align_vectors |
| scifort_spatial_rotation_bridge | align_vectors_sensitivity |  |  | scifort_spatial_rotation_align_vectors_sensitivity |  | spatial_rotation.align_vectors_sensitivity |
| scifort_spatial_rotation_bridge | apply |  |  | scifort_spatial_rotation_apply |  | spatial_rotation.apply |
| scifort_spatial_rotation_bridge | as_davenport |  |  | scifort_spatial_rotation_as_davenport |  | spatial_rotation.as_davenport |
| scifort_spatial_rotation_bridge | as_euler |  |  | scifort_spatial_rotation_as_euler |  | spatial_rotation.as_euler |
| scifort_spatial_rotation_bridge | as_matrix |  |  | scifort_spatial_rotation_as_matrix |  | spatial_rotation.as_matrix |
| scifort_spatial_rotation_bridge | as_mrp |  |  | scifort_spatial_rotation_as_mrp |  | spatial_rotation.as_mrp |
| scifort_spatial_rotation_bridge | as_quat |  |  | scifort_spatial_rotation_as_quat |  | spatial_rotation.as_quat |
| scifort_spatial_rotation_bridge | as_rotvec |  |  | scifort_spatial_rotation_as_rotvec |  | spatial_rotation.as_rotvec |
| scifort_spatial_rotation_bridge | compose |  |  | scifort_spatial_rotation_compose |  | spatial_rotation.compose |
| scifort_spatial_rotation_bridge | from_davenport_axes |  |  | scifort_spatial_rotation_from_davenport_axes |  | spatial_rotation.from_davenport_axes |
| scifort_spatial_rotation_bridge | from_davenport_axis |  |  | scifort_spatial_rotation_from_davenport_axis |  | spatial_rotation.from_davenport_axis |
| scifort_spatial_rotation_bridge | from_euler |  |  | scifort_spatial_rotation_from_euler |  | spatial_rotation.from_euler |
| scifort_spatial_rotation_bridge | from_matrix |  |  | scifort_spatial_rotation_from_matrix |  | spatial_rotation.from_matrix |
| scifort_spatial_rotation_bridge | from_mrp |  |  | scifort_spatial_rotation_from_mrp |  | spatial_rotation.from_mrp |
| scifort_spatial_rotation_bridge | from_quat |  |  | scifort_spatial_rotation_from_quat |  | spatial_rotation.from_quat |
| scifort_spatial_rotation_bridge | from_rotvec |  |  | scifort_spatial_rotation_from_rotvec |  | spatial_rotation.from_rotvec |
| scifort_spatial_rotation_bridge | identity |  |  | scifort_spatial_rotation_identity |  | spatial_rotation.identity |
| scifort_spatial_rotation_bridge | inverse |  |  | scifort_spatial_rotation_inverse |  | spatial_rotation.inverse |
| scifort_spatial_rotation_bridge | magnitude |  |  | scifort_spatial_rotation_magnitude |  | spatial_rotation.magnitude |
| scifort_spatial_rotation_bridge | mean |  |  | scifort_spatial_rotation_mean |  | spatial_rotation.mean |
| scifort_spatial_rotation_bridge | slerp |  |  | scifort_spatial_rotation_slerp |  | spatial_rotation.slerp |
| scifort_spatial_rotation_bridge | slerp_path |  |  | scifort_spatial_rotation_slerp_path |  | spatial_rotation.slerp_path |
| scifort_spatial_rotation_bridge | valid |  |  | scifort_spatial_rotation_valid |  | spatial_rotation.valid |
| scifort_spatial_rotation_grid_bridge | apply_vector |  |  | scifort_spatial_rotation_grid_apply_vector |  | spatial_rotation_grid.apply_vector |
| scifort_spatial_rotation_grid_bridge | apply_vectors |  |  | scifort_spatial_rotation_grid_apply_vectors |  | spatial_rotation_grid.apply_vectors |
| scifort_spatial_rotation_grid_bridge | as_davenport |  |  | scifort_spatial_rotation_grid_as_davenport |  | spatial_rotation_grid.as_davenport |
| scifort_spatial_rotation_grid_bridge | as_euler |  |  | scifort_spatial_rotation_grid_as_euler |  | spatial_rotation_grid.as_euler |
| scifort_spatial_rotation_grid_bridge | as_matrix |  |  | scifort_spatial_rotation_grid_as_matrix |  | spatial_rotation_grid.as_matrix |
| scifort_spatial_rotation_grid_bridge | as_mrp |  |  | scifort_spatial_rotation_grid_as_mrp |  | spatial_rotation_grid.as_mrp |
| scifort_spatial_rotation_grid_bridge | as_quat |  |  | scifort_spatial_rotation_grid_as_quat |  | spatial_rotation_grid.as_quat |
| scifort_spatial_rotation_grid_bridge | as_rotvec |  |  | scifort_spatial_rotation_grid_as_rotvec |  | spatial_rotation_grid.as_rotvec |
| scifort_spatial_rotation_grid_bridge | at |  |  | scifort_spatial_rotation_grid_at |  | spatial_rotation_grid.at |
| scifort_spatial_rotation_grid_bridge | compose_grid |  |  | scifort_spatial_rotation_grid_compose_grid |  | spatial_rotation_grid.compose_grid |
| scifort_spatial_rotation_grid_bridge | compose_rotation |  |  | scifort_spatial_rotation_grid_compose_rotation |  | spatial_rotation_grid.compose_rotation |
| scifort_spatial_rotation_grid_bridge | from_davenport |  |  | scifort_spatial_rotation_grid_from_davenport |  | spatial_rotation_grid.from_davenport |
| scifort_spatial_rotation_grid_bridge | from_euler |  |  | scifort_spatial_rotation_grid_from_euler |  | spatial_rotation_grid.from_euler |
| scifort_spatial_rotation_grid_bridge | from_matrix |  |  | scifort_spatial_rotation_grid_from_matrix |  | spatial_rotation_grid.from_matrix |
| scifort_spatial_rotation_grid_bridge | from_mrp |  |  | scifort_spatial_rotation_grid_from_mrp |  | spatial_rotation_grid.from_mrp |
| scifort_spatial_rotation_grid_bridge | from_quat |  |  | scifort_spatial_rotation_grid_from_quat |  | spatial_rotation_grid.from_quat |
| scifort_spatial_rotation_grid_bridge | from_rotations |  |  | scifort_spatial_rotation_grid_from_rotations |  | spatial_rotation_grid.from_rotations |
| scifort_spatial_rotation_grid_bridge | from_rotvec |  |  | scifort_spatial_rotation_grid_from_rotvec |  | spatial_rotation_grid.from_rotvec |
| scifort_spatial_rotation_grid_bridge | get_shape |  |  | scifort_spatial_rotation_grid_get_shape |  | spatial_rotation_grid.get_shape |
| scifort_spatial_rotation_grid_bridge | inverse |  |  | scifort_spatial_rotation_grid_inverse |  | spatial_rotation_grid.inverse |
| scifort_spatial_rotation_grid_bridge | magnitude |  |  | scifort_spatial_rotation_grid_magnitude |  | spatial_rotation_grid.magnitude |
| scifort_spatial_rotation_grid_bridge | mean |  |  | scifort_spatial_rotation_grid_mean |  | spatial_rotation_grid.mean |
| scifort_spatial_rotation_grid_bridge | random |  |  | scifort_spatial_rotation_grid_random |  | spatial_rotation_grid.random |
| scifort_spatial_rotation_grid_bridge | valid |  |  | scifort_spatial_rotation_grid_valid |  | spatial_rotation_grid.valid |
| scifort_spatial_rotation_nd_bridge | apply |  |  | scifort_spatial_rotation_nd_apply |  | spatial_rotation_nd.apply |
| scifort_spatial_rotation_nd_bridge | as_matrix |  |  | scifort_spatial_rotation_nd_as_matrix |  | spatial_rotation_nd.as_matrix |
| scifort_spatial_rotation_nd_bridge | as_quat |  |  | scifort_spatial_rotation_nd_as_quat |  | spatial_rotation_nd.as_quat |
| scifort_spatial_rotation_nd_bridge | as_rotvec |  |  | scifort_spatial_rotation_nd_as_rotvec |  | spatial_rotation_nd.as_rotvec |
| scifort_spatial_rotation_nd_bridge | at |  |  | scifort_spatial_rotation_nd_at |  | spatial_rotation_nd.at |
| scifort_spatial_rotation_nd_bridge | compose |  |  | scifort_spatial_rotation_nd_compose |  | spatial_rotation_nd.compose |
| scifort_spatial_rotation_nd_bridge | from_matrix |  |  | scifort_spatial_rotation_nd_from_matrix |  | spatial_rotation_nd.from_matrix |
| scifort_spatial_rotation_nd_bridge | from_quat |  |  | scifort_spatial_rotation_nd_from_quat |  | spatial_rotation_nd.from_quat |
| scifort_spatial_rotation_nd_bridge | from_rotations |  |  | scifort_spatial_rotation_nd_from_rotations |  | spatial_rotation_nd.from_rotations |
| scifort_spatial_rotation_nd_bridge | from_rotvec |  |  | scifort_spatial_rotation_nd_from_rotvec |  | spatial_rotation_nd.from_rotvec |
| scifort_spatial_rotation_nd_bridge | get_shape |  |  | scifort_spatial_rotation_nd_get_shape |  | spatial_rotation_nd.get_shape |
| scifort_spatial_rotation_nd_bridge | get_size |  |  | scifort_spatial_rotation_nd_size |  | spatial_rotation_nd.get_size |
| scifort_spatial_rotation_nd_bridge | identity |  |  | scifort_spatial_rotation_nd_identity |  | spatial_rotation_nd.identity |
| scifort_spatial_rotation_nd_bridge | inverse |  |  | scifort_spatial_rotation_nd_inverse |  | spatial_rotation_nd.inverse |
| scifort_spatial_rotation_nd_bridge | valid |  |  | scifort_spatial_rotation_nd_valid |  | spatial_rotation_nd.valid |
| scifort_spatial_rotation_rng_bridge | from_seed |  |  | scifort_spatial_rotation_rng_seed |  | spatial_rotation_rng.from_seed |
| scifort_spatial_rotation_rng_bridge | random_rotation |  |  | scifort_spatial_rotation_rng_random_rotation |  | spatial_rotation_rng.random_rotation |
| scifort_spatial_rotation_rng_bridge | random_stack |  |  | scifort_spatial_rotation_rng_random_stack |  | spatial_rotation_rng.random_stack |
| scifort_spatial_rotation_rng_bridge | uniform |  |  | scifort_spatial_rotation_rng_uniform |  | spatial_rotation_rng.uniform |
| scifort_spatial_rotation_rng_bridge | valid |  |  | scifort_spatial_rotation_rng_valid |  | spatial_rotation_rng.valid |
| scifort_spatial_rotation_spline_bridge | angular_acceleration |  |  | scifort_spatial_rotation_spline_angular_acceleration |  | spatial_rotation_spline.angular_acceleration |
| scifort_spatial_rotation_spline_bridge | angular_rate |  |  | scifort_spatial_rotation_spline_angular_rate |  | spatial_rotation_spline.angular_rate |
| scifort_spatial_rotation_spline_bridge | at |  |  | scifort_spatial_rotation_spline_at |  | spatial_rotation_spline.at |
| scifort_spatial_rotation_spline_bridge | evaluate_path |  |  | scifort_spatial_rotation_spline_evaluate_path |  | spatial_rotation_spline.evaluate_path |
| scifort_spatial_rotation_spline_bridge | evaluate_path_derivatives |  |  | scifort_spatial_rotation_spline_evaluate_path_derivatives |  | spatial_rotation_spline.evaluate_path_derivatives |
| scifort_spatial_rotation_spline_bridge | from_rotations |  |  | scifort_spatial_rotation_spline_from_rotations |  | spatial_rotation_spline.from_rotations |
| scifort_spatial_rotation_spline_bridge | valid |  |  | scifort_spatial_rotation_spline_valid |  | spatial_rotation_spline.valid |
| scifort_spatial_rotation_stack_bridge | apply_vector |  |  | scifort_spatial_rotation_stack_apply_vector |  | spatial_rotation_stack.apply_vector |
| scifort_spatial_rotation_stack_bridge | apply_vectors |  |  | scifort_spatial_rotation_stack_apply_vectors |  | spatial_rotation_stack.apply_vectors |
| scifort_spatial_rotation_stack_bridge | approx_equal |  |  | scifort_spatial_rotation_stack_approx_equal |  | spatial_rotation_stack.approx_equal |
| scifort_spatial_rotation_stack_bridge | as_davenport |  |  | scifort_spatial_rotation_stack_as_davenport |  | spatial_rotation_stack.as_davenport |
| scifort_spatial_rotation_stack_bridge | as_euler |  |  | scifort_spatial_rotation_stack_as_euler |  | spatial_rotation_stack.as_euler |
| scifort_spatial_rotation_stack_bridge | as_matrix |  |  | scifort_spatial_rotation_stack_as_matrix |  | spatial_rotation_stack.as_matrix |
| scifort_spatial_rotation_stack_bridge | as_mrp |  |  | scifort_spatial_rotation_stack_as_mrp |  | spatial_rotation_stack.as_mrp |
| scifort_spatial_rotation_stack_bridge | as_quat |  |  | scifort_spatial_rotation_stack_as_quat |  | spatial_rotation_stack.as_quat |
| scifort_spatial_rotation_stack_bridge | as_rotvec |  |  | scifort_spatial_rotation_stack_as_rotvec |  | spatial_rotation_stack.as_rotvec |
| scifort_spatial_rotation_stack_bridge | at |  |  | scifort_spatial_rotation_stack_at |  | spatial_rotation_stack.at |
| scifort_spatial_rotation_stack_bridge | compose_rotation |  |  | scifort_spatial_rotation_stack_compose_rotation |  | spatial_rotation_stack.compose_rotation |
| scifort_spatial_rotation_stack_bridge | compose_stack |  |  | scifort_spatial_rotation_stack_compose_stack |  | spatial_rotation_stack.compose_stack |
| scifort_spatial_rotation_stack_bridge | concatenate |  |  | scifort_spatial_rotation_stack_concatenate |  | spatial_rotation_stack.concatenate |
| scifort_spatial_rotation_stack_bridge | from_davenport |  |  | scifort_spatial_rotation_stack_from_davenport |  | spatial_rotation_stack.from_davenport |
| scifort_spatial_rotation_stack_bridge | from_euler |  |  | scifort_spatial_rotation_stack_from_euler |  | spatial_rotation_stack.from_euler |
| scifort_spatial_rotation_stack_bridge | from_matrix |  |  | scifort_spatial_rotation_stack_from_matrix |  | spatial_rotation_stack.from_matrix |
| scifort_spatial_rotation_stack_bridge | from_mrp |  |  | scifort_spatial_rotation_stack_from_mrp |  | spatial_rotation_stack.from_mrp |
| scifort_spatial_rotation_stack_bridge | from_quat |  |  | scifort_spatial_rotation_stack_from_quat |  | spatial_rotation_stack.from_quat |
| scifort_spatial_rotation_stack_bridge | from_rotations |  |  | scifort_spatial_rotation_stack_from_rotations |  | spatial_rotation_stack.from_rotations |
| scifort_spatial_rotation_stack_bridge | from_rotvec |  |  | scifort_spatial_rotation_stack_from_rotvec |  | spatial_rotation_stack.from_rotvec |
| scifort_spatial_rotation_stack_bridge | get_size |  |  | scifort_spatial_rotation_stack_size |  | spatial_rotation_stack.get_size |
| scifort_spatial_rotation_stack_bridge | identity |  |  | scifort_spatial_rotation_stack_identity |  | spatial_rotation_stack.identity |
| scifort_spatial_rotation_stack_bridge | inverse |  |  | scifort_spatial_rotation_stack_inverse |  | spatial_rotation_stack.inverse |
| scifort_spatial_rotation_stack_bridge | magnitude |  |  | scifort_spatial_rotation_stack_magnitude |  | spatial_rotation_stack.magnitude |
| scifort_spatial_rotation_stack_bridge | mean |  |  | scifort_spatial_rotation_stack_mean |  | spatial_rotation_stack.mean |
| scifort_spatial_rotation_stack_bridge | power |  |  | scifort_spatial_rotation_stack_power |  | spatial_rotation_stack.power |
| scifort_spatial_rotation_stack_bridge | slice |  |  | scifort_spatial_rotation_stack_slice |  | spatial_rotation_stack.slice |
| scifort_spatial_rotation_stack_bridge | valid |  |  | scifort_spatial_rotation_stack_valid |  | spatial_rotation_stack.valid |
| scifort_spatial_slerp_bridge | geometric_slerp_array |  |  | scifort_spatial_slerp_geometric_slerp_array |  | spatial_slerp.geometric_slerp_array |
| scifort_spatial_slerp_bridge | geometric_slerp_scalar |  |  | scifort_spatial_slerp_geometric_slerp_scalar |  | spatial_slerp.geometric_slerp_scalar |
| scifort_spatial_symmetry_bridge | create_group |  |  | scifort_spatial_symmetry_create_group |  | spatial_symmetry.create_group |
| scifort_spatial_symmetry_bridge | reduce_rotation_both |  |  | scifort_spatial_symmetry_reduce_rotation_both |  | spatial_symmetry.reduce_rotation_both |
| scifort_spatial_symmetry_bridge | reduce_rotation_both_indices |  |  | scifort_spatial_symmetry_reduce_rotation_both_indices |  | spatial_symmetry.reduce_rotation_both_indices |
| scifort_spatial_symmetry_bridge | reduce_rotation_left |  |  | scifort_spatial_symmetry_reduce_rotation_left |  | spatial_symmetry.reduce_rotation_left |
| scifort_spatial_symmetry_bridge | reduce_rotation_left_indices |  |  | scifort_spatial_symmetry_reduce_rotation_left_indices |  | spatial_symmetry.reduce_rotation_left_indices |
| scifort_spatial_symmetry_bridge | reduce_rotation_none |  |  | scifort_spatial_symmetry_reduce_rotation_none |  | spatial_symmetry.reduce_rotation_none |
| scifort_spatial_symmetry_bridge | reduce_rotation_none_indices |  |  | scifort_spatial_symmetry_reduce_rotation_none_indices |  | spatial_symmetry.reduce_rotation_none_indices |
| scifort_spatial_symmetry_bridge | reduce_rotation_right |  |  | scifort_spatial_symmetry_reduce_rotation_right |  | spatial_symmetry.reduce_rotation_right |
| scifort_spatial_symmetry_bridge | reduce_rotation_right_indices |  |  | scifort_spatial_symmetry_reduce_rotation_right_indices |  | spatial_symmetry.reduce_rotation_right_indices |
| scifort_spatial_symmetry_bridge | reduce_stack_both |  |  | scifort_spatial_symmetry_reduce_stack_both |  | spatial_symmetry.reduce_stack_both |
| scifort_spatial_symmetry_bridge | reduce_stack_both_indices |  |  | scifort_spatial_symmetry_reduce_stack_both_indices |  | spatial_symmetry.reduce_stack_both_indices |
| scifort_spatial_symmetry_bridge | reduce_stack_left |  |  | scifort_spatial_symmetry_reduce_stack_left |  | spatial_symmetry.reduce_stack_left |
| scifort_spatial_symmetry_bridge | reduce_stack_left_indices |  |  | scifort_spatial_symmetry_reduce_stack_left_indices |  | spatial_symmetry.reduce_stack_left_indices |
| scifort_spatial_symmetry_bridge | reduce_stack_none |  |  | scifort_spatial_symmetry_reduce_stack_none |  | spatial_symmetry.reduce_stack_none |
| scifort_spatial_symmetry_bridge | reduce_stack_none_indices |  |  | scifort_spatial_symmetry_reduce_stack_none_indices |  | spatial_symmetry.reduce_stack_none_indices |
| scifort_spatial_symmetry_bridge | reduce_stack_right |  |  | scifort_spatial_symmetry_reduce_stack_right |  | spatial_symmetry.reduce_stack_right |
| scifort_spatial_symmetry_bridge | reduce_stack_right_indices |  |  | scifort_spatial_symmetry_reduce_stack_right_indices |  | spatial_symmetry.reduce_stack_right_indices |
| scifort_spatial_transform_ownership | fb_owned_box_rigid |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_box_rigid_grid |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_box_rigid_nd |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_box_rigid_stack |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_box_rotation |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_box_rotation_grid |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_box_rotation_nd |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_box_rotation_rng |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_box_rotation_spline |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_box_rotation_stack |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_type_rigid |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_type_rigid_grid |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_type_rigid_nd |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_type_rigid_stack |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_type_rotation |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_type_rotation_grid |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_type_rotation_nd |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_type_rotation_rng |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_type_rotation_spline |  |  |  |  |  |
| scifort_spatial_transform_ownership | fb_owned_type_rotation_stack |  |  |  |  |  |
| scifort_spatial_transform_ownership | rigid_create |  |  | scifort_spatial_rigid_create |  | spatial_transform_ownership.rigid_create |
| scifort_spatial_transform_ownership | rigid_destroy |  |  | scifort_spatial_rigid_destroy |  | spatial_transform_ownership.rigid_destroy |
| scifort_spatial_transform_ownership | rigid_grid_create |  |  | scifort_spatial_rigid_grid_create |  | spatial_transform_ownership.rigid_grid_create |
| scifort_spatial_transform_ownership | rigid_grid_destroy |  |  | scifort_spatial_rigid_grid_destroy |  | spatial_transform_ownership.rigid_grid_destroy |
| scifort_spatial_transform_ownership | rigid_nd_create |  |  | scifort_spatial_rigid_nd_create |  | spatial_transform_ownership.rigid_nd_create |
| scifort_spatial_transform_ownership | rigid_nd_destroy |  |  | scifort_spatial_rigid_nd_destroy |  | spatial_transform_ownership.rigid_nd_destroy |
| scifort_spatial_transform_ownership | rigid_stack_create |  |  | scifort_spatial_rigid_stack_create |  | spatial_transform_ownership.rigid_stack_create |
| scifort_spatial_transform_ownership | rigid_stack_destroy |  |  | scifort_spatial_rigid_stack_destroy |  | spatial_transform_ownership.rigid_stack_destroy |
| scifort_spatial_transform_ownership | rotation_create |  |  | scifort_spatial_rotation_create |  | spatial_transform_ownership.rotation_create |
| scifort_spatial_transform_ownership | rotation_destroy |  |  | scifort_spatial_rotation_destroy |  | spatial_transform_ownership.rotation_destroy |
| scifort_spatial_transform_ownership | rotation_grid_create |  |  | scifort_spatial_rotation_grid_create |  | spatial_transform_ownership.rotation_grid_create |
| scifort_spatial_transform_ownership | rotation_grid_destroy |  |  | scifort_spatial_rotation_grid_destroy |  | spatial_transform_ownership.rotation_grid_destroy |
| scifort_spatial_transform_ownership | rotation_nd_create |  |  | scifort_spatial_rotation_nd_create |  | spatial_transform_ownership.rotation_nd_create |
| scifort_spatial_transform_ownership | rotation_nd_destroy |  |  | scifort_spatial_rotation_nd_destroy |  | spatial_transform_ownership.rotation_nd_destroy |
| scifort_spatial_transform_ownership | rotation_rng_create |  |  | scifort_spatial_rotation_rng_create |  | spatial_transform_ownership.rotation_rng_create |
| scifort_spatial_transform_ownership | rotation_rng_destroy |  |  | scifort_spatial_rotation_rng_destroy |  | spatial_transform_ownership.rotation_rng_destroy |
| scifort_spatial_transform_ownership | rotation_spline_create |  |  | scifort_spatial_rotation_spline_create |  | spatial_transform_ownership.rotation_spline_create |
| scifort_spatial_transform_ownership | rotation_spline_destroy |  |  | scifort_spatial_rotation_spline_destroy |  | spatial_transform_ownership.rotation_spline_destroy |
| scifort_spatial_transform_ownership | rotation_stack_create |  |  | scifort_spatial_rotation_stack_create |  | spatial_transform_ownership.rotation_stack_create |
| scifort_spatial_transform_ownership | rotation_stack_destroy |  |  | scifort_spatial_rotation_stack_destroy |  | spatial_transform_ownership.rotation_stack_destroy |
| scifort_spatial_voronoi_bridge | calculate_areas |  |  | scifort_spatial_voronoi_calculate_areas |  | spatial_voronoi.calculate_areas |
| scifort_spatial_voronoi_bridge | from_points |  |  | scifort_spatial_voronoi_from_points |  | spatial_voronoi.from_points |
| scifort_spatial_voronoi_bridge | get_center |  |  | scifort_spatial_voronoi_get_center |  | spatial_voronoi.get_center |
| scifort_spatial_voronoi_bridge | get_points |  |  | scifort_spatial_voronoi_get_points |  | spatial_voronoi.get_points |
| scifort_spatial_voronoi_bridge | get_radius |  |  | scifort_spatial_voronoi_get_radius |  | spatial_voronoi.get_radius |
| scifort_spatial_voronoi_bridge | get_region_offsets |  |  | scifort_spatial_voronoi_get_region_offsets |  | spatial_voronoi.get_region_offsets |
| scifort_spatial_voronoi_bridge | get_region_vertices |  |  | scifort_spatial_voronoi_get_region_vertices |  | spatial_voronoi.get_region_vertices |
| scifort_spatial_voronoi_bridge | get_simplices |  |  | scifort_spatial_voronoi_get_simplices |  | spatial_voronoi.get_simplices |
| scifort_spatial_voronoi_bridge | get_status |  |  | scifort_spatial_voronoi_get_status |  | spatial_voronoi.get_status |
| scifort_spatial_voronoi_bridge | get_vertices |  |  | scifort_spatial_voronoi_get_vertices |  | spatial_voronoi.get_vertices |
| scifort_spatial_voronoi_bridge | region |  |  | scifort_spatial_voronoi_region |  | spatial_voronoi.region |
| scifort_spatial_voronoi_bridge | region_measures |  |  | scifort_spatial_voronoi_region_measures |  | spatial_voronoi.region_measures |
| scifort_spatial_voronoi_bridge | valid |  |  | scifort_spatial_voronoi_valid |  | spatial_voronoi.valid |
| scifort_special_ortho_group | special_ortho_group_rvs |  |  | scifort_special_ortho_group_rvs_f64 |  | special_ortho_group.rvs |
| scifort_special_ortho_group | special_ortho_group_rvs_array |  |  | scifort_special_ortho_group_rvs_array_f64 |  | special_ortho_group.rvs_array |
| scifort_special_ortho_group | special_ortho_group_status_invalid_shape |  |  |  |  |  |
| scifort_special_ortho_group | special_ortho_group_status_numerical_failure |  |  |  |  |  |
| scifort_special_ortho_group | special_ortho_group_status_success |  |  |  |  |  |
| scifort_spence_values_bridge | values_spence |  |  | scifort_spence_f64 |  | spence_values.spence |
| scifort_spence_values_bridge | values_spence_array |  |  | scifort_spence_array_f64 |  | spence_values.spence_array |
| scifort_spherical_bessel | riccati_jn |  |  | scifort_riccati_jn_f64 |  | riccati_bessel.riccati_jn |
| scifort_spherical_bessel | riccati_yn |  |  | scifort_riccati_yn_f64 |  | riccati_bessel.riccati_yn |
| scifort_spherical_bessel | spherical_bessel_status_invalid_argument |  |  |  |  |  |
| scifort_spherical_bessel | spherical_bessel_status_success |  |  |  |  |  |
| scifort_spherical_bessel | spherical_in |  |  |  |  |  |
| scifort_spherical_bessel | spherical_jn |  |  |  |  |  |
| scifort_spherical_bessel | spherical_kn |  |  |  |  |  |
| scifort_spherical_bessel | spherical_yn |  |  |  |  |  |
| scifort_spherical_bessel_values_bridge | values_spherical_in |  |  | scifort_spherical_in_f64 |  | spherical_bessel_values.spherical_in |
| scifort_spherical_bessel_values_bridge | values_spherical_in_array |  |  | scifort_spherical_in_array_f64 |  | spherical_bessel_values.spherical_in_array |
| scifort_spherical_bessel_values_bridge | values_spherical_jn |  |  | scifort_spherical_jn_f64 |  | spherical_bessel_values.spherical_jn |
| scifort_spherical_bessel_values_bridge | values_spherical_jn_array |  |  | scifort_spherical_jn_array_f64 |  | spherical_bessel_values.spherical_jn_array |
| scifort_spherical_bessel_values_bridge | values_spherical_kn |  |  | scifort_spherical_kn_f64 |  | spherical_bessel_values.spherical_kn |
| scifort_spherical_bessel_values_bridge | values_spherical_kn_array |  |  | scifort_spherical_kn_array_f64 |  | spherical_bessel_values.spherical_kn_array |
| scifort_spherical_bessel_values_bridge | values_spherical_yn |  |  | scifort_spherical_yn_f64 |  | spherical_bessel_values.spherical_yn |
| scifort_spherical_bessel_values_bridge | values_spherical_yn_array |  |  | scifort_spherical_yn_array_f64 |  | spherical_bessel_values.spherical_yn_array |
| scifort_spheroidal_values_bridge | values_obl_ang1 |  |  | scifort_obl_ang1_f64 |  | spheroidal_values.obl_ang1 |
| scifort_spheroidal_values_bridge | values_obl_ang1_array |  |  | scifort_obl_ang1_array_f64 |  | spheroidal_values.obl_ang1_array |
| scifort_spheroidal_values_bridge | values_obl_ang1_cv |  |  | scifort_obl_ang1_cv_f64 |  | spheroidal_values.obl_ang1_cv |
| scifort_spheroidal_values_bridge | values_obl_ang1_cv_array |  |  | scifort_obl_ang1_cv_array_f64 |  | spheroidal_values.obl_ang1_cv_array |
| scifort_spheroidal_values_bridge | values_obl_cv |  |  | scifort_obl_cv_f64 |  | spheroidal_values.obl_cv |
| scifort_spheroidal_values_bridge | values_obl_cv_array |  |  | scifort_obl_cv_array_f64 |  | spheroidal_values.obl_cv_array |
| scifort_spheroidal_values_bridge | values_obl_cv_seq |  |  | scifort_obl_cv_seq_f64 |  | spheroidal_values.obl_cv_seq |
| scifort_spheroidal_values_bridge | values_obl_rad1 |  |  | scifort_obl_rad1_f64 |  | spheroidal_values.obl_rad1 |
| scifort_spheroidal_values_bridge | values_obl_rad1_array |  |  | scifort_obl_rad1_array_f64 |  | spheroidal_values.obl_rad1_array |
| scifort_spheroidal_values_bridge | values_obl_rad1_cv |  |  | scifort_obl_rad1_cv_f64 |  | spheroidal_values.obl_rad1_cv |
| scifort_spheroidal_values_bridge | values_obl_rad1_cv_array |  |  | scifort_obl_rad1_cv_array_f64 |  | spheroidal_values.obl_rad1_cv_array |
| scifort_spheroidal_values_bridge | values_obl_rad2 |  |  | scifort_obl_rad2_f64 |  | spheroidal_values.obl_rad2 |
| scifort_spheroidal_values_bridge | values_obl_rad2_array |  |  | scifort_obl_rad2_array_f64 |  | spheroidal_values.obl_rad2_array |
| scifort_spheroidal_values_bridge | values_obl_rad2_cv |  |  | scifort_obl_rad2_cv_f64 |  | spheroidal_values.obl_rad2_cv |
| scifort_spheroidal_values_bridge | values_obl_rad2_cv_array |  |  | scifort_obl_rad2_cv_array_f64 |  | spheroidal_values.obl_rad2_cv_array |
| scifort_spheroidal_values_bridge | values_pro_ang1 |  |  | scifort_pro_ang1_f64 |  | spheroidal_values.pro_ang1 |
| scifort_spheroidal_values_bridge | values_pro_ang1_array |  |  | scifort_pro_ang1_array_f64 |  | spheroidal_values.pro_ang1_array |
| scifort_spheroidal_values_bridge | values_pro_ang1_cv |  |  | scifort_pro_ang1_cv_f64 |  | spheroidal_values.pro_ang1_cv |
| scifort_spheroidal_values_bridge | values_pro_ang1_cv_array |  |  | scifort_pro_ang1_cv_array_f64 |  | spheroidal_values.pro_ang1_cv_array |
| scifort_spheroidal_values_bridge | values_pro_cv |  |  | scifort_pro_cv_f64 |  | spheroidal_values.pro_cv |
| scifort_spheroidal_values_bridge | values_pro_cv_array |  |  | scifort_pro_cv_array_f64 |  | spheroidal_values.pro_cv_array |
| scifort_spheroidal_values_bridge | values_pro_cv_seq |  |  | scifort_pro_cv_seq_f64 |  | spheroidal_values.pro_cv_seq |
| scifort_spheroidal_values_bridge | values_pro_rad1 |  |  | scifort_pro_rad1_f64 |  | spheroidal_values.pro_rad1 |
| scifort_spheroidal_values_bridge | values_pro_rad1_array |  |  | scifort_pro_rad1_array_f64 |  | spheroidal_values.pro_rad1_array |
| scifort_spheroidal_values_bridge | values_pro_rad1_cv |  |  | scifort_pro_rad1_cv_f64 |  | spheroidal_values.pro_rad1_cv |
| scifort_spheroidal_values_bridge | values_pro_rad1_cv_array |  |  | scifort_pro_rad1_cv_array_f64 |  | spheroidal_values.pro_rad1_cv_array |
| scifort_spheroidal_values_bridge | values_pro_rad2 |  |  | scifort_pro_rad2_f64 |  | spheroidal_values.pro_rad2 |
| scifort_spheroidal_values_bridge | values_pro_rad2_array |  |  | scifort_pro_rad2_array_f64 |  | spheroidal_values.pro_rad2_array |
| scifort_spheroidal_values_bridge | values_pro_rad2_cv |  |  | scifort_pro_rad2_cv_f64 |  | spheroidal_values.pro_rad2_cv |
| scifort_spheroidal_values_bridge | values_pro_rad2_cv_array |  |  | scifort_pro_rad2_cv_array_f64 |  | spheroidal_values.pro_rad2_cv_array |
| scifort_spline_nd_bridge | affine_complex |  |  | scifort_spline_nd_affine_complex |  | spline_nd.affine_complex |
| scifort_spline_nd_bridge | affine_real |  |  | scifort_spline_nd_affine_real |  | spline_nd.affine_real |
| scifort_spline_nd_bridge | coordinate_grid_complex |  |  | scifort_spline_nd_coordinate_grid_complex |  | spline_nd.coordinate_grid_complex |
| scifort_spline_nd_bridge | coordinate_grid_real |  |  | scifort_spline_nd_coordinate_grid_real |  | spline_nd.coordinate_grid_real |
| scifort_spline_nd_bridge | coordinates_complex |  |  | scifort_spline_nd_coordinates_complex |  | spline_nd.coordinates_complex |
| scifort_spline_nd_bridge | coordinates_real |  |  | scifort_spline_nd_coordinates_real |  | spline_nd.coordinates_real |
| scifort_spline_nd_bridge | cubic_complex |  |  | scifort_spline_nd_cubic_complex |  | spline_nd.cubic_complex |
| scifort_spline_nd_bridge | cubic_real |  |  | scifort_spline_nd_cubic_real |  | spline_nd.cubic_real |
| scifort_spline_nd_bridge | filter_all_complex |  |  | scifort_spline_nd_filter_all_complex |  | spline_nd.filter_all_complex |
| scifort_spline_nd_bridge | filter_all_real |  |  | scifort_spline_nd_filter_all_real |  | spline_nd.filter_all_real |
| scifort_spline_nd_bridge | filter_axis_complex |  |  | scifort_spline_nd_filter_axis_complex |  | spline_nd.filter_axis_complex |
| scifort_spline_nd_bridge | filter_axis_real |  |  | scifort_spline_nd_filter_axis_real |  | spline_nd.filter_axis_real |
| scifort_spline_nd_bridge | geometric_complex |  |  | scifort_spline_nd_geometric_complex |  | spline_nd.geometric_complex |
| scifort_spline_nd_bridge | geometric_real |  |  | scifort_spline_nd_geometric_real |  | spline_nd.geometric_real |
| scifort_spline_nd_bridge | quadratic_complex |  |  | scifort_spline_nd_quadratic_complex |  | spline_nd.quadratic_complex |
| scifort_spline_nd_bridge | quadratic_real |  |  | scifort_spline_nd_quadratic_real |  | spline_nd.quadratic_real |
| scifort_spline_nd_bridge | rotate_complex |  |  | scifort_spline_nd_rotate_complex |  | spline_nd.rotate_complex |
| scifort_spline_nd_bridge | rotate_real |  |  | scifort_spline_nd_rotate_real |  | spline_nd.rotate_real |
| scifort_spline_nd_bridge | rotate_shape_nd |  |  | scifort_spline_nd_rotate_shape_nd |  | spline_nd.rotate_shape_nd |
| scifort_spline_nd_bridge | shift_complex |  |  | scifort_spline_nd_shift_complex |  | spline_nd.shift_complex |
| scifort_spline_nd_bridge | shift_real |  |  | scifort_spline_nd_shift_real |  | spline_nd.shift_real |
| scifort_spline_nd_bridge | zoom_complex |  |  | scifort_spline_nd_zoom_complex |  | spline_nd.zoom_complex |
| scifort_spline_nd_bridge | zoom_complex_scalar |  |  | scifort_spline_nd_zoom_complex_scalar |  | spline_nd.zoom_complex_scalar |
| scifort_spline_nd_bridge | zoom_real |  |  | scifort_spline_nd_zoom_real |  | spline_nd.zoom_real |
| scifort_spline_nd_bridge | zoom_real_scalar |  |  | scifort_spline_nd_zoom_real_scalar |  | spline_nd.zoom_real_scalar |
| scifort_spline_nd_bridge | zoom_shape_scalar |  |  | scifort_spline_nd_zoom_shape_scalar |  | spline_nd.zoom_shape_scalar |
| scifort_spline_nd_bridge | zoom_shape_vector |  |  | scifort_spline_nd_zoom_shape_vector |  | spline_nd.zoom_shape_vector |
| scifort_spline_nd_ownership | fb_owned_box_spline |  |  |  |  |  |
| scifort_spline_nd_ownership | fb_owned_type_spline |  |  |  |  |  |
| scifort_spline_nd_ownership | plan_create |  |  | scifort_spline_nd_create_plan |  | spline_nd_ownership.plan_create |
| scifort_spline_nd_ownership | plan_destroy |  |  | scifort_spline_nd_destroy_plan |  | spline_nd_ownership.plan_destroy |
| scifort_spline_nd_plan_bridge | affine_complex |  |  | scifort_spline_nd_plan_affine_complex |  | spline_nd_plan.affine_complex |
| scifort_spline_nd_plan_bridge | affine_gradient_complex |  |  | scifort_spline_nd_plan_affine_gradient_complex |  | spline_nd_plan.affine_gradient_complex |
| scifort_spline_nd_plan_bridge | affine_gradient_real |  |  | scifort_spline_nd_plan_affine_gradient_real |  | spline_nd_plan.affine_gradient_real |
| scifort_spline_nd_plan_bridge | affine_hessian_complex |  |  | scifort_spline_nd_plan_affine_hessian_complex |  | spline_nd_plan.affine_hessian_complex |
| scifort_spline_nd_plan_bridge | affine_hessian_real |  |  | scifort_spline_nd_plan_affine_hessian_real |  | spline_nd_plan.affine_hessian_real |
| scifort_spline_nd_plan_bridge | affine_real |  |  | scifort_spline_nd_plan_affine_real |  | spline_nd_plan.affine_real |
| scifort_spline_nd_plan_bridge | complex |  |  | scifort_spline_nd_plan_complex |  | spline_nd_plan.complex |
| scifort_spline_nd_plan_bridge | displacement_complex |  |  | scifort_spline_nd_plan_displacement_complex |  | spline_nd_plan.displacement_complex |
| scifort_spline_nd_plan_bridge | displacement_gradient_complex |  |  | scifort_spline_nd_plan_displacement_gradient_complex |  | spline_nd_plan.displacement_gradient_complex |
| scifort_spline_nd_plan_bridge | displacement_gradient_real |  |  | scifort_spline_nd_plan_displacement_gradient_real |  | spline_nd_plan.displacement_gradient_real |
| scifort_spline_nd_plan_bridge | displacement_grid_complex |  |  | scifort_spline_nd_plan_displacement_grid_complex |  | spline_nd_plan.displacement_grid_complex |
| scifort_spline_nd_plan_bridge | displacement_grid_gradient_complex |  |  | scifort_spline_nd_plan_displacement_grid_gradient_complex |  | spline_nd_plan.displacement_grid_gradient_complex |
| scifort_spline_nd_plan_bridge | displacement_grid_gradient_real |  |  | scifort_spline_nd_plan_displacement_grid_gradient_real |  | spline_nd_plan.displacement_grid_gradient_real |
| scifort_spline_nd_plan_bridge | displacement_grid_hessian_complex |  |  | scifort_spline_nd_plan_displacement_grid_hessian_complex |  | spline_nd_plan.displacement_grid_hessian_complex |
| scifort_spline_nd_plan_bridge | displacement_grid_hessian_real |  |  | scifort_spline_nd_plan_displacement_grid_hessian_real |  | spline_nd_plan.displacement_grid_hessian_real |
| scifort_spline_nd_plan_bridge | displacement_grid_real |  |  | scifort_spline_nd_plan_displacement_grid_real |  | spline_nd_plan.displacement_grid_real |
| scifort_spline_nd_plan_bridge | displacement_hessian_complex |  |  | scifort_spline_nd_plan_displacement_hessian_complex |  | spline_nd_plan.displacement_hessian_complex |
| scifort_spline_nd_plan_bridge | displacement_hessian_real |  |  | scifort_spline_nd_plan_displacement_hessian_real |  | spline_nd_plan.displacement_hessian_real |
| scifort_spline_nd_plan_bridge | displacement_real |  |  | scifort_spline_nd_plan_displacement_real |  | spline_nd_plan.displacement_real |
| scifort_spline_nd_plan_bridge | geometric_batch_complex |  |  | scifort_spline_nd_plan_geometric_batch_complex |  | spline_nd_plan.geometric_batch_complex |
| scifort_spline_nd_plan_bridge | geometric_batch_real |  |  | scifort_spline_nd_plan_geometric_batch_real |  | spline_nd_plan.geometric_batch_real |
| scifort_spline_nd_plan_bridge | geometric_complex |  |  | scifort_spline_nd_plan_geometric_complex |  | spline_nd_plan.geometric_complex |
| scifort_spline_nd_plan_bridge | geometric_real |  |  | scifort_spline_nd_plan_geometric_real |  | spline_nd_plan.geometric_real |
| scifort_spline_nd_plan_bridge | gradient_complex |  |  | scifort_spline_nd_plan_gradient_complex |  | spline_nd_plan.gradient_complex |
| scifort_spline_nd_plan_bridge | gradient_real |  |  | scifort_spline_nd_plan_gradient_real |  | spline_nd_plan.gradient_real |
| scifort_spline_nd_plan_bridge | grid_complex |  |  | scifort_spline_nd_plan_grid_complex |  | spline_nd_plan.grid_complex |
| scifort_spline_nd_plan_bridge | grid_gradient_complex |  |  | scifort_spline_nd_plan_grid_gradient_complex |  | spline_nd_plan.grid_gradient_complex |
| scifort_spline_nd_plan_bridge | grid_gradient_real |  |  | scifort_spline_nd_plan_grid_gradient_real |  | spline_nd_plan.grid_gradient_real |
| scifort_spline_nd_plan_bridge | grid_hessian_complex |  |  | scifort_spline_nd_plan_grid_hessian_complex |  | spline_nd_plan.grid_hessian_complex |
| scifort_spline_nd_plan_bridge | grid_hessian_real |  |  | scifort_spline_nd_plan_grid_hessian_real |  | spline_nd_plan.grid_hessian_real |
| scifort_spline_nd_plan_bridge | grid_real |  |  | scifort_spline_nd_plan_grid_real |  | spline_nd_plan.grid_real |
| scifort_spline_nd_plan_bridge | hessian_complex |  |  | scifort_spline_nd_plan_hessian_complex |  | spline_nd_plan.hessian_complex |
| scifort_spline_nd_plan_bridge | hessian_real |  |  | scifort_spline_nd_plan_hessian_real |  | spline_nd_plan.hessian_real |
| scifort_spline_nd_plan_bridge | prepare_complex |  |  | scifort_spline_nd_plan_prepare_complex |  | spline_nd_plan.prepare_complex |
| scifort_spline_nd_plan_bridge | prepare_real |  |  | scifort_spline_nd_plan_prepare_real |  | spline_nd_plan.prepare_real |
| scifort_spline_nd_plan_bridge | real |  |  | scifort_spline_nd_plan_real |  | spline_nd_plan.real |
| scifort_spline_nd_tensor_bridge | tensor_complex |  |  | scifort_spline_nd_tensor_tensor_complex |  | spline_nd_tensor.tensor_complex |
| scifort_spline_nd_tensor_bridge | tensor_real |  |  | scifort_spline_nd_tensor_tensor_real |  | spline_nd_tensor.tensor_real |
| scifort_statistical_legacy_bridge | extra_kolmogi | scifort_kolmogi_f64 | scifort_kolmogi_vec_f64 |  | scifort_kolmogi_elementwise_f64 | statistical_legacy.kolmogi |
| scifort_statistical_legacy_bridge | extra_kolmogorov | scifort_kolmogorov_f64 | scifort_kolmogorov_vec_f64 |  | scifort_kolmogorov_elementwise_f64 | statistical_legacy.kolmogorov |
| scifort_statistical_legacy_bridge | extra_smirnov | scifort_smirnov_f64 | scifort_smirnov_vec_f64 |  | scifort_smirnov_elementwise_f64 | statistical_legacy.smirnov |
| scifort_statistical_legacy_bridge | extra_smirnovi | scifort_smirnovi_f64 | scifort_smirnovi_vec_f64 |  | scifort_smirnovi_elementwise_f64 | statistical_legacy.smirnovi |
| scifort_statistical_legacy_bridge | extra_tklmbda | scifort_tklmbda_f64 | scifort_tklmbda_vec_f64 |  | scifort_tklmbda_elementwise_f64 | statistical_legacy.tklmbda |
| scifort_structured_matrix_bridge | convolution_rows |  |  | scifort_matrix_convolution_geometry_convolution_rows_f64 |  | matrix_convolution_geometry.convolution_rows |
| scifort_struve_values_bridge | values_it2struve0 |  |  | scifort_it2struve0_f64 |  | struve_values.it2struve0 |
| scifort_struve_values_bridge | values_it2struve0_array |  |  | scifort_it2struve0_array_f64 |  | struve_values.it2struve0_array |
| scifort_struve_values_bridge | values_itmodstruve0 |  |  | scifort_itmodstruve0_f64 |  | struve_values.itmodstruve0 |
| scifort_struve_values_bridge | values_itmodstruve0_array |  |  | scifort_itmodstruve0_array_f64 |  | struve_values.itmodstruve0_array |
| scifort_struve_values_bridge | values_itstruve0 |  |  | scifort_itstruve0_f64 |  | struve_values.itstruve0 |
| scifort_struve_values_bridge | values_itstruve0_array |  |  | scifort_itstruve0_array_f64 |  | struve_values.itstruve0_array |
| scifort_struve_values_bridge | values_modstruve |  |  | scifort_modstruve_f64 |  | struve_values.modstruve |
| scifort_struve_values_bridge | values_modstruve_array |  |  | scifort_modstruve_array_f64 |  | struve_values.modstruve_array |
| scifort_struve_values_bridge | values_struve |  |  | scifort_struve_f64 |  | struve_values.struve |
| scifort_struve_values_bridge | values_struve_array |  |  | scifort_struve_array_f64 |  | struve_values.struve_array |
| scifort_student_t | t_cdf | scifort_t_cdf_f64 | scifort_t_cdf_vec_f64 |  | scifort_t_cdf_elementwise_f64 | t.cdf |
| scifort_student_t | t_isf | scifort_t_isf_f64 | scifort_t_isf_vec_f64 |  | scifort_t_isf_elementwise_f64 | t.isf |
| scifort_student_t | t_logcdf | scifort_t_logcdf_f64 | scifort_t_logcdf_vec_f64 |  | scifort_t_logcdf_elementwise_f64 | t.logcdf |
| scifort_student_t | t_logpdf | scifort_t_logpdf_f64 | scifort_t_logpdf_vec_f64 |  | scifort_t_logpdf_elementwise_f64 | t.logpdf |
| scifort_student_t | t_logsf | scifort_t_logsf_f64 | scifort_t_logsf_vec_f64 |  | scifort_t_logsf_elementwise_f64 | t.logsf |
| scifort_student_t | t_pdf | scifort_t_pdf_f64 | scifort_t_pdf_vec_f64 |  | scifort_t_pdf_elementwise_f64 | t.pdf |
| scifort_student_t | t_ppf | scifort_t_ppf_f64 | scifort_t_ppf_vec_f64 |  | scifort_t_ppf_elementwise_f64 | t.ppf |
| scifort_student_t | t_sf | scifort_t_sf_f64 | scifort_t_sf_vec_f64 |  | scifort_t_sf_elementwise_f64 | t.sf |
| scifort_studentized_range_probability_bridge | studentized_range_cdf | scifort_studentized_range_cdf_f64 | scifort_studentized_range_cdf_vec_f64 |  | scifort_studentized_range_cdf_elementwise_f64 | studentized_range.cdf |
| scifort_studentized_range_probability_bridge | studentized_range_isf | scifort_studentized_range_isf_f64 | scifort_studentized_range_isf_vec_f64 |  | scifort_studentized_range_isf_elementwise_f64 | studentized_range.isf |
| scifort_studentized_range_probability_bridge | studentized_range_logcdf | scifort_studentized_range_logcdf_f64 | scifort_studentized_range_logcdf_vec_f64 |  | scifort_studentized_range_logcdf_elementwise_f64 | studentized_range.logcdf |
| scifort_studentized_range_probability_bridge | studentized_range_logpdf | scifort_studentized_range_logpdf_f64 | scifort_studentized_range_logpdf_vec_f64 |  | scifort_studentized_range_logpdf_elementwise_f64 | studentized_range.logpdf |
| scifort_studentized_range_probability_bridge | studentized_range_logsf | scifort_studentized_range_logsf_f64 | scifort_studentized_range_logsf_vec_f64 |  | scifort_studentized_range_logsf_elementwise_f64 | studentized_range.logsf |
| scifort_studentized_range_probability_bridge | studentized_range_pdf | scifort_studentized_range_pdf_f64 | scifort_studentized_range_pdf_vec_f64 |  | scifort_studentized_range_pdf_elementwise_f64 | studentized_range.pdf |
| scifort_studentized_range_probability_bridge | studentized_range_ppf | scifort_studentized_range_ppf_f64 | scifort_studentized_range_ppf_vec_f64 |  | scifort_studentized_range_ppf_elementwise_f64 | studentized_range.ppf |
| scifort_studentized_range_probability_bridge | studentized_range_sf | scifort_studentized_range_sf_f64 | scifort_studentized_range_sf_vec_f64 |  | scifort_studentized_range_sf_elementwise_f64 | studentized_range.sf |
| scifort_subspace_bridge | null_space_bounded |  |  | scifort_subspaces_complex_null_space_bounded_f64 |  | subspaces_complex.null_space_bounded |
| scifort_subspace_bridge | orth_bounded |  |  | scifort_subspaces_complex_orth_bounded_f64 |  | subspaces_complex.orth_bounded |
| scifort_subspace_bridge | subspace_angles_bounded |  |  | scifort_subspace_angles_cc_subspace_angles_bounded_f64 |  | subspace_angles_cc.subspace_angles_bounded |
| scifort_summary_batch_bridge | summary_dirichlet_cov |  |  | scifort_dirichlet_cov_batch_f64 |  | summary_batch.dirichlet_cov |
| scifort_summary_batch_bridge | summary_dirichlet_entropy |  |  | scifort_dirichlet_entropy_batch_f64 |  | summary_batch.dirichlet_entropy |
| scifort_summary_batch_bridge | summary_dirichlet_mean |  |  | scifort_dirichlet_mean_batch_f64 |  | summary_batch.dirichlet_mean |
| scifort_summary_batch_bridge | summary_dirichlet_multinomial_cov |  |  | scifort_dirichlet_multinomial_cov_batch_f64 |  | summary_batch.dirichlet_multinomial_cov |
| scifort_summary_batch_bridge | summary_dirichlet_multinomial_mean |  |  | scifort_dirichlet_multinomial_mean_batch_f64 |  | summary_batch.dirichlet_multinomial_mean |
| scifort_summary_batch_bridge | summary_dirichlet_multinomial_var |  |  | scifort_dirichlet_multinomial_var_batch_f64 |  | summary_batch.dirichlet_multinomial_var |
| scifort_summary_batch_bridge | summary_dirichlet_var |  |  | scifort_dirichlet_var_batch_f64 |  | summary_batch.dirichlet_var |
| scifort_summary_batch_bridge | summary_multinomial_cov |  |  | scifort_multinomial_cov_batch_f64 |  | summary_batch.multinomial_cov |
| scifort_summary_batch_bridge | summary_multinomial_entropy |  |  | scifort_multinomial_entropy_batch_f64 |  | summary_batch.multinomial_entropy |
| scifort_summary_batch_bridge | summary_multinomial_mean |  |  | scifort_multinomial_mean_batch_f64 |  | summary_batch.multinomial_mean |
| scifort_summary_batch_bridge | summary_multivariate_hypergeom_cov |  |  | scifort_multivariate_hypergeom_cov_batch_f64 |  | summary_batch.multivariate_hypergeom_cov |
| scifort_summary_batch_bridge | summary_multivariate_hypergeom_mean |  |  | scifort_multivariate_hypergeom_mean_batch_f64 |  | summary_batch.multivariate_hypergeom_mean |
| scifort_summary_batch_bridge | summary_multivariate_hypergeom_var |  |  | scifort_multivariate_hypergeom_var_batch_f64 |  | summary_batch.multivariate_hypergeom_var |
| scifort_summary_batch_bridge | summary_normal_inverse_gamma_mean |  |  | scifort_normal_inverse_gamma_mean_batch_f64 |  | summary_batch.normal_inverse_gamma_mean |
| scifort_summary_batch_bridge | summary_normal_inverse_gamma_var |  |  | scifort_normal_inverse_gamma_var_batch_f64 |  | summary_batch.normal_inverse_gamma_var |
| scifort_summary_batch_bridge | summary_random_table_mean |  |  | scifort_random_table_mean_batch_f64 |  | summary_batch.random_table_mean |
| scifort_summary_batch_bridge | summary_vonmises_fisher_entropy |  |  | scifort_vonmises_fisher_entropy_batch_f64 |  | summary_batch.vonmises_fisher_entropy |
| scifort_trapezoid_probability_bridge | trapezoid_cdf | scifort_trapezoid_cdf_f64 | scifort_trapezoid_cdf_vec_f64 |  | scifort_trapezoid_cdf_elementwise_f64 | trapezoid.cdf |
| scifort_trapezoid_probability_bridge | trapezoid_isf | scifort_trapezoid_isf_f64 | scifort_trapezoid_isf_vec_f64 |  | scifort_trapezoid_isf_elementwise_f64 | trapezoid.isf |
| scifort_trapezoid_probability_bridge | trapezoid_logcdf | scifort_trapezoid_logcdf_f64 | scifort_trapezoid_logcdf_vec_f64 |  | scifort_trapezoid_logcdf_elementwise_f64 | trapezoid.logcdf |
| scifort_trapezoid_probability_bridge | trapezoid_logpdf | scifort_trapezoid_logpdf_f64 | scifort_trapezoid_logpdf_vec_f64 |  | scifort_trapezoid_logpdf_elementwise_f64 | trapezoid.logpdf |
| scifort_trapezoid_probability_bridge | trapezoid_logsf | scifort_trapezoid_logsf_f64 | scifort_trapezoid_logsf_vec_f64 |  | scifort_trapezoid_logsf_elementwise_f64 | trapezoid.logsf |
| scifort_trapezoid_probability_bridge | trapezoid_pdf | scifort_trapezoid_pdf_f64 | scifort_trapezoid_pdf_vec_f64 |  | scifort_trapezoid_pdf_elementwise_f64 | trapezoid.pdf |
| scifort_trapezoid_probability_bridge | trapezoid_ppf | scifort_trapezoid_ppf_f64 | scifort_trapezoid_ppf_vec_f64 |  | scifort_trapezoid_ppf_elementwise_f64 | trapezoid.ppf |
| scifort_trapezoid_probability_bridge | trapezoid_sf | scifort_trapezoid_sf_f64 | scifort_trapezoid_sf_vec_f64 |  | scifort_trapezoid_sf_elementwise_f64 | trapezoid.sf |
| scifort_triang_probability_bridge | triang_cdf | scifort_triang_cdf_f64 | scifort_triang_cdf_vec_f64 |  | scifort_triang_cdf_elementwise_f64 | triang.cdf |
| scifort_triang_probability_bridge | triang_isf | scifort_triang_isf_f64 | scifort_triang_isf_vec_f64 |  | scifort_triang_isf_elementwise_f64 | triang.isf |
| scifort_triang_probability_bridge | triang_logcdf | scifort_triang_logcdf_f64 | scifort_triang_logcdf_vec_f64 |  | scifort_triang_logcdf_elementwise_f64 | triang.logcdf |
| scifort_triang_probability_bridge | triang_logpdf | scifort_triang_logpdf_f64 | scifort_triang_logpdf_vec_f64 |  | scifort_triang_logpdf_elementwise_f64 | triang.logpdf |
| scifort_triang_probability_bridge | triang_logsf | scifort_triang_logsf_f64 | scifort_triang_logsf_vec_f64 |  | scifort_triang_logsf_elementwise_f64 | triang.logsf |
| scifort_triang_probability_bridge | triang_pdf | scifort_triang_pdf_f64 | scifort_triang_pdf_vec_f64 |  | scifort_triang_pdf_elementwise_f64 | triang.pdf |
| scifort_triang_probability_bridge | triang_ppf | scifort_triang_ppf_f64 | scifort_triang_ppf_vec_f64 |  | scifort_triang_ppf_elementwise_f64 | triang.ppf |
| scifort_triang_probability_bridge | triang_sf | scifort_triang_sf_f64 | scifort_triang_sf_vec_f64 |  | scifort_triang_sf_elementwise_f64 | triang.sf |
| scifort_truncexpon_probability_bridge | truncexpon_cdf | scifort_truncexpon_cdf_f64 | scifort_truncexpon_cdf_vec_f64 |  | scifort_truncexpon_cdf_elementwise_f64 | truncexpon.cdf |
| scifort_truncexpon_probability_bridge | truncexpon_isf | scifort_truncexpon_isf_f64 | scifort_truncexpon_isf_vec_f64 |  | scifort_truncexpon_isf_elementwise_f64 | truncexpon.isf |
| scifort_truncexpon_probability_bridge | truncexpon_logcdf | scifort_truncexpon_logcdf_f64 | scifort_truncexpon_logcdf_vec_f64 |  | scifort_truncexpon_logcdf_elementwise_f64 | truncexpon.logcdf |
| scifort_truncexpon_probability_bridge | truncexpon_logpdf | scifort_truncexpon_logpdf_f64 | scifort_truncexpon_logpdf_vec_f64 |  | scifort_truncexpon_logpdf_elementwise_f64 | truncexpon.logpdf |
| scifort_truncexpon_probability_bridge | truncexpon_logsf | scifort_truncexpon_logsf_f64 | scifort_truncexpon_logsf_vec_f64 |  | scifort_truncexpon_logsf_elementwise_f64 | truncexpon.logsf |
| scifort_truncexpon_probability_bridge | truncexpon_pdf | scifort_truncexpon_pdf_f64 | scifort_truncexpon_pdf_vec_f64 |  | scifort_truncexpon_pdf_elementwise_f64 | truncexpon.pdf |
| scifort_truncexpon_probability_bridge | truncexpon_ppf | scifort_truncexpon_ppf_f64 | scifort_truncexpon_ppf_vec_f64 |  | scifort_truncexpon_ppf_elementwise_f64 | truncexpon.ppf |
| scifort_truncexpon_probability_bridge | truncexpon_sf | scifort_truncexpon_sf_f64 | scifort_truncexpon_sf_vec_f64 |  | scifort_truncexpon_sf_elementwise_f64 | truncexpon.sf |
| scifort_truncnorm_probability_bridge | truncnorm_cdf | scifort_truncnorm_cdf_f64 | scifort_truncnorm_cdf_vec_f64 |  | scifort_truncnorm_cdf_elementwise_f64 | truncnorm.cdf |
| scifort_truncnorm_probability_bridge | truncnorm_isf | scifort_truncnorm_isf_f64 | scifort_truncnorm_isf_vec_f64 |  | scifort_truncnorm_isf_elementwise_f64 | truncnorm.isf |
| scifort_truncnorm_probability_bridge | truncnorm_logcdf | scifort_truncnorm_logcdf_f64 | scifort_truncnorm_logcdf_vec_f64 |  | scifort_truncnorm_logcdf_elementwise_f64 | truncnorm.logcdf |
| scifort_truncnorm_probability_bridge | truncnorm_logpdf | scifort_truncnorm_logpdf_f64 | scifort_truncnorm_logpdf_vec_f64 |  | scifort_truncnorm_logpdf_elementwise_f64 | truncnorm.logpdf |
| scifort_truncnorm_probability_bridge | truncnorm_logsf | scifort_truncnorm_logsf_f64 | scifort_truncnorm_logsf_vec_f64 |  | scifort_truncnorm_logsf_elementwise_f64 | truncnorm.logsf |
| scifort_truncnorm_probability_bridge | truncnorm_pdf | scifort_truncnorm_pdf_f64 | scifort_truncnorm_pdf_vec_f64 |  | scifort_truncnorm_pdf_elementwise_f64 | truncnorm.pdf |
| scifort_truncnorm_probability_bridge | truncnorm_ppf | scifort_truncnorm_ppf_f64 | scifort_truncnorm_ppf_vec_f64 |  | scifort_truncnorm_ppf_elementwise_f64 | truncnorm.ppf |
| scifort_truncnorm_probability_bridge | truncnorm_sf | scifort_truncnorm_sf_f64 | scifort_truncnorm_sf_vec_f64 |  | scifort_truncnorm_sf_elementwise_f64 | truncnorm.sf |
| scifort_truncpareto_probability_bridge | truncpareto_cdf | scifort_truncpareto_cdf_f64 | scifort_truncpareto_cdf_vec_f64 |  | scifort_truncpareto_cdf_elementwise_f64 | truncpareto.cdf |
| scifort_truncpareto_probability_bridge | truncpareto_isf | scifort_truncpareto_isf_f64 | scifort_truncpareto_isf_vec_f64 |  | scifort_truncpareto_isf_elementwise_f64 | truncpareto.isf |
| scifort_truncpareto_probability_bridge | truncpareto_logcdf | scifort_truncpareto_logcdf_f64 | scifort_truncpareto_logcdf_vec_f64 |  | scifort_truncpareto_logcdf_elementwise_f64 | truncpareto.logcdf |
| scifort_truncpareto_probability_bridge | truncpareto_logpdf | scifort_truncpareto_logpdf_f64 | scifort_truncpareto_logpdf_vec_f64 |  | scifort_truncpareto_logpdf_elementwise_f64 | truncpareto.logpdf |
| scifort_truncpareto_probability_bridge | truncpareto_logsf | scifort_truncpareto_logsf_f64 | scifort_truncpareto_logsf_vec_f64 |  | scifort_truncpareto_logsf_elementwise_f64 | truncpareto.logsf |
| scifort_truncpareto_probability_bridge | truncpareto_pdf | scifort_truncpareto_pdf_f64 | scifort_truncpareto_pdf_vec_f64 |  | scifort_truncpareto_pdf_elementwise_f64 | truncpareto.pdf |
| scifort_truncpareto_probability_bridge | truncpareto_ppf | scifort_truncpareto_ppf_f64 | scifort_truncpareto_ppf_vec_f64 |  | scifort_truncpareto_ppf_elementwise_f64 | truncpareto.ppf |
| scifort_truncpareto_probability_bridge | truncpareto_sf | scifort_truncpareto_sf_f64 | scifort_truncpareto_sf_vec_f64 |  | scifort_truncpareto_sf_elementwise_f64 | truncpareto.sf |
| scifort_truncweibull_min_probability_bridge | truncweibull_min_cdf | scifort_truncweibull_min_cdf_f64 | scifort_truncweibull_min_cdf_vec_f64 |  | scifort_truncweibull_min_cdf_elementwise_f64 | truncweibull_min.cdf |
| scifort_truncweibull_min_probability_bridge | truncweibull_min_isf | scifort_truncweibull_min_isf_f64 | scifort_truncweibull_min_isf_vec_f64 |  | scifort_truncweibull_min_isf_elementwise_f64 | truncweibull_min.isf |
| scifort_truncweibull_min_probability_bridge | truncweibull_min_logcdf | scifort_truncweibull_min_logcdf_f64 | scifort_truncweibull_min_logcdf_vec_f64 |  | scifort_truncweibull_min_logcdf_elementwise_f64 | truncweibull_min.logcdf |
| scifort_truncweibull_min_probability_bridge | truncweibull_min_logpdf | scifort_truncweibull_min_logpdf_f64 | scifort_truncweibull_min_logpdf_vec_f64 |  | scifort_truncweibull_min_logpdf_elementwise_f64 | truncweibull_min.logpdf |
| scifort_truncweibull_min_probability_bridge | truncweibull_min_logsf | scifort_truncweibull_min_logsf_f64 | scifort_truncweibull_min_logsf_vec_f64 |  | scifort_truncweibull_min_logsf_elementwise_f64 | truncweibull_min.logsf |
| scifort_truncweibull_min_probability_bridge | truncweibull_min_pdf | scifort_truncweibull_min_pdf_f64 | scifort_truncweibull_min_pdf_vec_f64 |  | scifort_truncweibull_min_pdf_elementwise_f64 | truncweibull_min.pdf |
| scifort_truncweibull_min_probability_bridge | truncweibull_min_ppf | scifort_truncweibull_min_ppf_f64 | scifort_truncweibull_min_ppf_vec_f64 |  | scifort_truncweibull_min_ppf_elementwise_f64 | truncweibull_min.ppf |
| scifort_truncweibull_min_probability_bridge | truncweibull_min_sf | scifort_truncweibull_min_sf_f64 | scifort_truncweibull_min_sf_vec_f64 |  | scifort_truncweibull_min_sf_elementwise_f64 | truncweibull_min.sf |
| scifort_tukeylambda_probability_bridge | tukeylambda_cdf | scifort_tukeylambda_cdf_f64 | scifort_tukeylambda_cdf_vec_f64 |  | scifort_tukeylambda_cdf_elementwise_f64 | tukeylambda.cdf |
| scifort_tukeylambda_probability_bridge | tukeylambda_isf | scifort_tukeylambda_isf_f64 | scifort_tukeylambda_isf_vec_f64 |  | scifort_tukeylambda_isf_elementwise_f64 | tukeylambda.isf |
| scifort_tukeylambda_probability_bridge | tukeylambda_logcdf | scifort_tukeylambda_logcdf_f64 | scifort_tukeylambda_logcdf_vec_f64 |  | scifort_tukeylambda_logcdf_elementwise_f64 | tukeylambda.logcdf |
| scifort_tukeylambda_probability_bridge | tukeylambda_logpdf | scifort_tukeylambda_logpdf_f64 | scifort_tukeylambda_logpdf_vec_f64 |  | scifort_tukeylambda_logpdf_elementwise_f64 | tukeylambda.logpdf |
| scifort_tukeylambda_probability_bridge | tukeylambda_logsf | scifort_tukeylambda_logsf_f64 | scifort_tukeylambda_logsf_vec_f64 |  | scifort_tukeylambda_logsf_elementwise_f64 | tukeylambda.logsf |
| scifort_tukeylambda_probability_bridge | tukeylambda_pdf | scifort_tukeylambda_pdf_f64 | scifort_tukeylambda_pdf_vec_f64 |  | scifort_tukeylambda_pdf_elementwise_f64 | tukeylambda.pdf |
| scifort_tukeylambda_probability_bridge | tukeylambda_ppf | scifort_tukeylambda_ppf_f64 | scifort_tukeylambda_ppf_vec_f64 |  | scifort_tukeylambda_ppf_elementwise_f64 | tukeylambda.ppf |
| scifort_tukeylambda_probability_bridge | tukeylambda_sf | scifort_tukeylambda_sf_f64 | scifort_tukeylambda_sf_vec_f64 |  | scifort_tukeylambda_sf_elementwise_f64 | tukeylambda.sf |
| scifort_uniform_direction | uniform_direction_rvs |  |  | scifort_uniform_direction_rvs_f64 |  | uniform_direction.rvs |
| scifort_uniform_direction | uniform_direction_rvs_array |  |  | scifort_uniform_direction_rvs_array_f64 |  | uniform_direction.rvs_array |
| scifort_uniform_direction | uniform_direction_status_invalid_shape |  |  |  |  |  |
| scifort_uniform_direction | uniform_direction_status_numerical_failure |  |  |  |  |  |
| scifort_uniform_direction | uniform_direction_status_success |  |  |  |  |  |
| scifort_uniform_probability_bridge | uniform_cdf | scifort_uniform_cdf_f64 | scifort_uniform_cdf_vec_f64 |  | scifort_uniform_cdf_elementwise_f64 | uniform.cdf |
| scifort_uniform_probability_bridge | uniform_isf | scifort_uniform_isf_f64 | scifort_uniform_isf_vec_f64 |  | scifort_uniform_isf_elementwise_f64 | uniform.isf |
| scifort_uniform_probability_bridge | uniform_logcdf | scifort_uniform_logcdf_f64 | scifort_uniform_logcdf_vec_f64 |  | scifort_uniform_logcdf_elementwise_f64 | uniform.logcdf |
| scifort_uniform_probability_bridge | uniform_logpdf | scifort_uniform_logpdf_f64 | scifort_uniform_logpdf_vec_f64 |  | scifort_uniform_logpdf_elementwise_f64 | uniform.logpdf |
| scifort_uniform_probability_bridge | uniform_logsf | scifort_uniform_logsf_f64 | scifort_uniform_logsf_vec_f64 |  | scifort_uniform_logsf_elementwise_f64 | uniform.logsf |
| scifort_uniform_probability_bridge | uniform_pdf | scifort_uniform_pdf_f64 | scifort_uniform_pdf_vec_f64 |  | scifort_uniform_pdf_elementwise_f64 | uniform.pdf |
| scifort_uniform_probability_bridge | uniform_ppf | scifort_uniform_ppf_f64 | scifort_uniform_ppf_vec_f64 |  | scifort_uniform_ppf_elementwise_f64 | uniform.ppf |
| scifort_uniform_probability_bridge | uniform_sf | scifort_uniform_sf_f64 | scifort_uniform_sf_vec_f64 |  | scifort_uniform_sf_elementwise_f64 | uniform.sf |
| scifort_unitary_group | unitary_group_rvs |  |  | scifort_unitary_group_rvs_f64 |  | unitary_group.rvs |
| scifort_unitary_group | unitary_group_rvs_array |  |  | scifort_unitary_group_rvs_array_f64 |  | unitary_group.rvs_array |
| scifort_unitary_group | unitary_group_status_invalid_shape |  |  |  |  |  |
| scifort_unitary_group | unitary_group_status_numerical_failure |  |  |  |  |  |
| scifort_unitary_group | unitary_group_status_success |  |  |  |  |  |
| scifort_vonmises_fisher | vonmises_fisher_entropy |  |  | scifort_vonmises_fisher_entropy_f64 |  | vonmises_fisher.entropy |
| scifort_vonmises_fisher | vonmises_fisher_fit |  |  | scifort_vonmises_fisher_fit_f64 |  | vonmises_fisher.fit |
| scifort_vonmises_fisher | vonmises_fisher_logpdf |  |  | scifort_vonmises_fisher_logpdf_f64 |  | vonmises_fisher.logpdf |
| scifort_vonmises_fisher | vonmises_fisher_pdf |  |  | scifort_vonmises_fisher_pdf_f64 |  | vonmises_fisher.pdf |
| scifort_vonmises_fisher | vonmises_fisher_rvs |  |  | scifort_vonmises_fisher_rvs_f64 |  | vonmises_fisher.rvs |
| scifort_vonmises_fisher | vonmises_fisher_rvs_array |  |  | scifort_vonmises_fisher_rvs_array_f64 |  | vonmises_fisher.rvs_array |
| scifort_vonmises_fisher | vonmises_fisher_status_invalid_parameter |  |  |  |  |  |
| scifort_vonmises_fisher | vonmises_fisher_status_invalid_shape |  |  |  |  |  |
| scifort_vonmises_fisher | vonmises_fisher_status_numerical_failure |  |  |  |  |  |
| scifort_vonmises_fisher | vonmises_fisher_status_success |  |  |  |  |  |
| scifort_vonmises_line_probability_bridge | vonmises_line_cdf | scifort_vonmises_line_cdf_f64 | scifort_vonmises_line_cdf_vec_f64 |  | scifort_vonmises_line_cdf_elementwise_f64 | vonmises_line.cdf |
| scifort_vonmises_line_probability_bridge | vonmises_line_isf | scifort_vonmises_line_isf_f64 | scifort_vonmises_line_isf_vec_f64 |  | scifort_vonmises_line_isf_elementwise_f64 | vonmises_line.isf |
| scifort_vonmises_line_probability_bridge | vonmises_line_logcdf | scifort_vonmises_line_logcdf_f64 | scifort_vonmises_line_logcdf_vec_f64 |  | scifort_vonmises_line_logcdf_elementwise_f64 | vonmises_line.logcdf |
| scifort_vonmises_line_probability_bridge | vonmises_line_logpdf | scifort_vonmises_line_logpdf_f64 | scifort_vonmises_line_logpdf_vec_f64 |  | scifort_vonmises_line_logpdf_elementwise_f64 | vonmises_line.logpdf |
| scifort_vonmises_line_probability_bridge | vonmises_line_logsf | scifort_vonmises_line_logsf_f64 | scifort_vonmises_line_logsf_vec_f64 |  | scifort_vonmises_line_logsf_elementwise_f64 | vonmises_line.logsf |
| scifort_vonmises_line_probability_bridge | vonmises_line_pdf | scifort_vonmises_line_pdf_f64 | scifort_vonmises_line_pdf_vec_f64 |  | scifort_vonmises_line_pdf_elementwise_f64 | vonmises_line.pdf |
| scifort_vonmises_line_probability_bridge | vonmises_line_ppf | scifort_vonmises_line_ppf_f64 | scifort_vonmises_line_ppf_vec_f64 |  | scifort_vonmises_line_ppf_elementwise_f64 | vonmises_line.ppf |
| scifort_vonmises_line_probability_bridge | vonmises_line_sf | scifort_vonmises_line_sf_f64 | scifort_vonmises_line_sf_vec_f64 |  | scifort_vonmises_line_sf_elementwise_f64 | vonmises_line.sf |
| scifort_vonmises_probability_bridge | vonmises_cdf | scifort_vonmises_cdf_f64 | scifort_vonmises_cdf_vec_f64 |  | scifort_vonmises_cdf_elementwise_f64 | vonmises.cdf |
| scifort_vonmises_probability_bridge | vonmises_isf | scifort_vonmises_isf_f64 | scifort_vonmises_isf_vec_f64 |  | scifort_vonmises_isf_elementwise_f64 | vonmises.isf |
| scifort_vonmises_probability_bridge | vonmises_logcdf | scifort_vonmises_logcdf_f64 | scifort_vonmises_logcdf_vec_f64 |  | scifort_vonmises_logcdf_elementwise_f64 | vonmises.logcdf |
| scifort_vonmises_probability_bridge | vonmises_logpdf | scifort_vonmises_logpdf_f64 | scifort_vonmises_logpdf_vec_f64 |  | scifort_vonmises_logpdf_elementwise_f64 | vonmises.logpdf |
| scifort_vonmises_probability_bridge | vonmises_logsf | scifort_vonmises_logsf_f64 | scifort_vonmises_logsf_vec_f64 |  | scifort_vonmises_logsf_elementwise_f64 | vonmises.logsf |
| scifort_vonmises_probability_bridge | vonmises_pdf | scifort_vonmises_pdf_f64 | scifort_vonmises_pdf_vec_f64 |  | scifort_vonmises_pdf_elementwise_f64 | vonmises.pdf |
| scifort_vonmises_probability_bridge | vonmises_ppf | scifort_vonmises_ppf_f64 | scifort_vonmises_ppf_vec_f64 |  | scifort_vonmises_ppf_elementwise_f64 | vonmises.ppf |
| scifort_vonmises_probability_bridge | vonmises_sf | scifort_vonmises_sf_f64 | scifort_vonmises_sf_vec_f64 |  | scifort_vonmises_sf_elementwise_f64 | vonmises.sf |
| scifort_wald_probability_bridge | wald_cdf | scifort_wald_cdf_f64 | scifort_wald_cdf_vec_f64 |  | scifort_wald_cdf_elementwise_f64 | wald.cdf |
| scifort_wald_probability_bridge | wald_isf | scifort_wald_isf_f64 | scifort_wald_isf_vec_f64 |  | scifort_wald_isf_elementwise_f64 | wald.isf |
| scifort_wald_probability_bridge | wald_logcdf | scifort_wald_logcdf_f64 | scifort_wald_logcdf_vec_f64 |  | scifort_wald_logcdf_elementwise_f64 | wald.logcdf |
| scifort_wald_probability_bridge | wald_logpdf | scifort_wald_logpdf_f64 | scifort_wald_logpdf_vec_f64 |  | scifort_wald_logpdf_elementwise_f64 | wald.logpdf |
| scifort_wald_probability_bridge | wald_logsf | scifort_wald_logsf_f64 | scifort_wald_logsf_vec_f64 |  | scifort_wald_logsf_elementwise_f64 | wald.logsf |
| scifort_wald_probability_bridge | wald_pdf | scifort_wald_pdf_f64 | scifort_wald_pdf_vec_f64 |  | scifort_wald_pdf_elementwise_f64 | wald.pdf |
| scifort_wald_probability_bridge | wald_ppf | scifort_wald_ppf_f64 | scifort_wald_ppf_vec_f64 |  | scifort_wald_ppf_elementwise_f64 | wald.ppf |
| scifort_wald_probability_bridge | wald_sf | scifort_wald_sf_f64 | scifort_wald_sf_vec_f64 |  | scifort_wald_sf_elementwise_f64 | wald.sf |
| scifort_weibull | weibull_cdf | scifort_weibull_cdf_f64 | scifort_weibull_cdf_vec_f64 |  | scifort_weibull_cdf_elementwise_f64 | weibull.cdf |
| scifort_weibull | weibull_isf | scifort_weibull_isf_f64 | scifort_weibull_isf_vec_f64 |  | scifort_weibull_isf_elementwise_f64 | weibull.isf |
| scifort_weibull | weibull_logcdf | scifort_weibull_logcdf_f64 | scifort_weibull_logcdf_vec_f64 |  | scifort_weibull_logcdf_elementwise_f64 | weibull.logcdf |
| scifort_weibull | weibull_logpdf | scifort_weibull_logpdf_f64 | scifort_weibull_logpdf_vec_f64 |  | scifort_weibull_logpdf_elementwise_f64 | weibull.logpdf |
| scifort_weibull | weibull_logsf | scifort_weibull_logsf_f64 | scifort_weibull_logsf_vec_f64 |  | scifort_weibull_logsf_elementwise_f64 | weibull.logsf |
| scifort_weibull | weibull_pdf | scifort_weibull_pdf_f64 | scifort_weibull_pdf_vec_f64 |  | scifort_weibull_pdf_elementwise_f64 | weibull.pdf |
| scifort_weibull | weibull_ppf | scifort_weibull_ppf_f64 | scifort_weibull_ppf_vec_f64 |  | scifort_weibull_ppf_elementwise_f64 | weibull.ppf |
| scifort_weibull | weibull_sf | scifort_weibull_sf_f64 | scifort_weibull_sf_vec_f64 |  | scifort_weibull_sf_elementwise_f64 | weibull.sf |
| scifort_weibull_max_probability_bridge | weibull_max_cdf | scifort_weibull_max_cdf_f64 | scifort_weibull_max_cdf_vec_f64 |  | scifort_weibull_max_cdf_elementwise_f64 | weibull_max.cdf |
| scifort_weibull_max_probability_bridge | weibull_max_isf | scifort_weibull_max_isf_f64 | scifort_weibull_max_isf_vec_f64 |  | scifort_weibull_max_isf_elementwise_f64 | weibull_max.isf |
| scifort_weibull_max_probability_bridge | weibull_max_logcdf | scifort_weibull_max_logcdf_f64 | scifort_weibull_max_logcdf_vec_f64 |  | scifort_weibull_max_logcdf_elementwise_f64 | weibull_max.logcdf |
| scifort_weibull_max_probability_bridge | weibull_max_logpdf | scifort_weibull_max_logpdf_f64 | scifort_weibull_max_logpdf_vec_f64 |  | scifort_weibull_max_logpdf_elementwise_f64 | weibull_max.logpdf |
| scifort_weibull_max_probability_bridge | weibull_max_logsf | scifort_weibull_max_logsf_f64 | scifort_weibull_max_logsf_vec_f64 |  | scifort_weibull_max_logsf_elementwise_f64 | weibull_max.logsf |
| scifort_weibull_max_probability_bridge | weibull_max_pdf | scifort_weibull_max_pdf_f64 | scifort_weibull_max_pdf_vec_f64 |  | scifort_weibull_max_pdf_elementwise_f64 | weibull_max.pdf |
| scifort_weibull_max_probability_bridge | weibull_max_ppf | scifort_weibull_max_ppf_f64 | scifort_weibull_max_ppf_vec_f64 |  | scifort_weibull_max_ppf_elementwise_f64 | weibull_max.ppf |
| scifort_weibull_max_probability_bridge | weibull_max_sf | scifort_weibull_max_sf_f64 | scifort_weibull_max_sf_vec_f64 |  | scifort_weibull_max_sf_elementwise_f64 | weibull_max.sf |
| scifort_wishart | wishart_entropy |  |  | scifort_wishart_entropy_f64 |  | wishart.entropy |
| scifort_wishart | wishart_logpdf |  |  | scifort_wishart_logpdf_f64 |  | wishart.logpdf |
| scifort_wishart | wishart_mean |  |  | scifort_wishart_mean_f64 |  | wishart.mean |
| scifort_wishart | wishart_mode |  |  | scifort_wishart_mode_f64 |  | wishart.mode |
| scifort_wishart | wishart_pdf |  |  | scifort_wishart_pdf_f64 |  | wishart.pdf |
| scifort_wishart | wishart_rvs |  |  |  |  |  |
| scifort_wishart | wishart_rvs_array |  |  | scifort_wishart_rvs_array_f64 |  | wishart.rvs_array |
| scifort_wishart | wishart_status_invalid_parameter |  |  |  |  |  |
| scifort_wishart | wishart_status_invalid_shape |  |  |  |  |  |
| scifort_wishart | wishart_status_linalg_failure |  |  |  |  |  |
| scifort_wishart | wishart_status_success |  |  |  |  |  |
| scifort_wishart | wishart_var |  |  | scifort_wishart_var_f64 |  | wishart.var |
| scifort_wrapcauchy_probability_bridge | wrapcauchy_cdf | scifort_wrapcauchy_cdf_f64 | scifort_wrapcauchy_cdf_vec_f64 |  | scifort_wrapcauchy_cdf_elementwise_f64 | wrapcauchy.cdf |
| scifort_wrapcauchy_probability_bridge | wrapcauchy_isf | scifort_wrapcauchy_isf_f64 | scifort_wrapcauchy_isf_vec_f64 |  | scifort_wrapcauchy_isf_elementwise_f64 | wrapcauchy.isf |
| scifort_wrapcauchy_probability_bridge | wrapcauchy_logcdf | scifort_wrapcauchy_logcdf_f64 | scifort_wrapcauchy_logcdf_vec_f64 |  | scifort_wrapcauchy_logcdf_elementwise_f64 | wrapcauchy.logcdf |
| scifort_wrapcauchy_probability_bridge | wrapcauchy_logpdf | scifort_wrapcauchy_logpdf_f64 | scifort_wrapcauchy_logpdf_vec_f64 |  | scifort_wrapcauchy_logpdf_elementwise_f64 | wrapcauchy.logpdf |
| scifort_wrapcauchy_probability_bridge | wrapcauchy_logsf | scifort_wrapcauchy_logsf_f64 | scifort_wrapcauchy_logsf_vec_f64 |  | scifort_wrapcauchy_logsf_elementwise_f64 | wrapcauchy.logsf |
| scifort_wrapcauchy_probability_bridge | wrapcauchy_pdf | scifort_wrapcauchy_pdf_f64 | scifort_wrapcauchy_pdf_vec_f64 |  | scifort_wrapcauchy_pdf_elementwise_f64 | wrapcauchy.pdf |
| scifort_wrapcauchy_probability_bridge | wrapcauchy_ppf | scifort_wrapcauchy_ppf_f64 | scifort_wrapcauchy_ppf_vec_f64 |  | scifort_wrapcauchy_ppf_elementwise_f64 | wrapcauchy.ppf |
| scifort_wrapcauchy_probability_bridge | wrapcauchy_sf | scifort_wrapcauchy_sf_f64 | scifort_wrapcauchy_sf_vec_f64 |  | scifort_wrapcauchy_sf_elementwise_f64 | wrapcauchy.sf |
| scifort_wright_bessel_values_bridge | values_log_wright_bessel |  |  | scifort_log_wright_bessel_f64 |  | wright_bessel_values.log_wright_bessel |
| scifort_wright_bessel_values_bridge | values_log_wright_bessel_array |  |  | scifort_log_wright_bessel_array_f64 |  | wright_bessel_values.log_wright_bessel_array |
| scifort_wright_bessel_values_bridge | values_wright_bessel |  |  | scifort_wright_bessel_f64 |  | wright_bessel_values.wright_bessel |
| scifort_wright_bessel_values_bridge | values_wright_bessel_array |  |  | scifort_wright_bessel_array_f64 |  | wright_bessel_values.wright_bessel_array |
| scifort_yulesimon_probability_bridge | yulesimon_cdf | scifort_yulesimon_cdf_f64 | scifort_yulesimon_cdf_vec_f64 |  | scifort_yulesimon_cdf_elementwise_f64 | yulesimon.cdf |
| scifort_yulesimon_probability_bridge | yulesimon_isf | scifort_yulesimon_isf_f64 | scifort_yulesimon_isf_vec_f64 |  | scifort_yulesimon_isf_elementwise_f64 | yulesimon.isf |
| scifort_yulesimon_probability_bridge | yulesimon_logcdf | scifort_yulesimon_logcdf_f64 | scifort_yulesimon_logcdf_vec_f64 |  | scifort_yulesimon_logcdf_elementwise_f64 | yulesimon.logcdf |
| scifort_yulesimon_probability_bridge | yulesimon_logpmf | scifort_yulesimon_logpmf_f64 | scifort_yulesimon_logpmf_vec_f64 |  | scifort_yulesimon_logpmf_elementwise_f64 | yulesimon.logpmf |
| scifort_yulesimon_probability_bridge | yulesimon_logsf | scifort_yulesimon_logsf_f64 | scifort_yulesimon_logsf_vec_f64 |  | scifort_yulesimon_logsf_elementwise_f64 | yulesimon.logsf |
| scifort_yulesimon_probability_bridge | yulesimon_pmf | scifort_yulesimon_pmf_f64 | scifort_yulesimon_pmf_vec_f64 |  | scifort_yulesimon_pmf_elementwise_f64 | yulesimon.pmf |
| scifort_yulesimon_probability_bridge | yulesimon_ppf | scifort_yulesimon_ppf_f64 | scifort_yulesimon_ppf_vec_f64 |  | scifort_yulesimon_ppf_elementwise_f64 | yulesimon.ppf |
| scifort_yulesimon_probability_bridge | yulesimon_sf | scifort_yulesimon_sf_f64 | scifort_yulesimon_sf_vec_f64 |  | scifort_yulesimon_sf_elementwise_f64 | yulesimon.sf |
| scifort_zipf_probability_bridge | zipf_cdf | scifort_zipf_cdf_f64 | scifort_zipf_cdf_vec_f64 |  | scifort_zipf_cdf_elementwise_f64 | zipf.cdf |
| scifort_zipf_probability_bridge | zipf_isf | scifort_zipf_isf_f64 | scifort_zipf_isf_vec_f64 |  | scifort_zipf_isf_elementwise_f64 | zipf.isf |
| scifort_zipf_probability_bridge | zipf_logcdf | scifort_zipf_logcdf_f64 | scifort_zipf_logcdf_vec_f64 |  | scifort_zipf_logcdf_elementwise_f64 | zipf.logcdf |
| scifort_zipf_probability_bridge | zipf_logpmf | scifort_zipf_logpmf_f64 | scifort_zipf_logpmf_vec_f64 |  | scifort_zipf_logpmf_elementwise_f64 | zipf.logpmf |
| scifort_zipf_probability_bridge | zipf_logsf | scifort_zipf_logsf_f64 | scifort_zipf_logsf_vec_f64 |  | scifort_zipf_logsf_elementwise_f64 | zipf.logsf |
| scifort_zipf_probability_bridge | zipf_pmf | scifort_zipf_pmf_f64 | scifort_zipf_pmf_vec_f64 |  | scifort_zipf_pmf_elementwise_f64 | zipf.pmf |
| scifort_zipf_probability_bridge | zipf_ppf | scifort_zipf_ppf_f64 | scifort_zipf_ppf_vec_f64 |  | scifort_zipf_ppf_elementwise_f64 | zipf.ppf |
| scifort_zipf_probability_bridge | zipf_sf | scifort_zipf_sf_f64 | scifort_zipf_sf_vec_f64 |  | scifort_zipf_sf_elementwise_f64 | zipf.sf |
| scifort_zipfian_probability_bridge | zipfian_cdf | scifort_zipfian_cdf_f64 | scifort_zipfian_cdf_vec_f64 |  | scifort_zipfian_cdf_elementwise_f64 | zipfian.cdf |
| scifort_zipfian_probability_bridge | zipfian_isf | scifort_zipfian_isf_f64 | scifort_zipfian_isf_vec_f64 |  | scifort_zipfian_isf_elementwise_f64 | zipfian.isf |
| scifort_zipfian_probability_bridge | zipfian_logcdf | scifort_zipfian_logcdf_f64 | scifort_zipfian_logcdf_vec_f64 |  | scifort_zipfian_logcdf_elementwise_f64 | zipfian.logcdf |
| scifort_zipfian_probability_bridge | zipfian_logpmf | scifort_zipfian_logpmf_f64 | scifort_zipfian_logpmf_vec_f64 |  | scifort_zipfian_logpmf_elementwise_f64 | zipfian.logpmf |
| scifort_zipfian_probability_bridge | zipfian_logsf | scifort_zipfian_logsf_f64 | scifort_zipfian_logsf_vec_f64 |  | scifort_zipfian_logsf_elementwise_f64 | zipfian.logsf |
| scifort_zipfian_probability_bridge | zipfian_pmf | scifort_zipfian_pmf_f64 | scifort_zipfian_pmf_vec_f64 |  | scifort_zipfian_pmf_elementwise_f64 | zipfian.pmf |
| scifort_zipfian_probability_bridge | zipfian_ppf | scifort_zipfian_ppf_f64 | scifort_zipfian_ppf_vec_f64 |  | scifort_zipfian_ppf_elementwise_f64 | zipfian.ppf |
| scifort_zipfian_probability_bridge | zipfian_sf | scifort_zipfian_sf_f64 | scifort_zipfian_sf_vec_f64 |  | scifort_zipfian_sf_elementwise_f64 | zipfian.sf |

C-manifest exclusion reasons and generated/existing symbol distinctions are in the JSON.
