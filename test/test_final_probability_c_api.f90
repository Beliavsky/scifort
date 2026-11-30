! SPDX-License-Identifier: MIT
program test_final_probability_c_api
    use, intrinsic :: iso_c_binding, only : c_size_t, c_int, c_loc, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, &
        ieee_positive_inf, ieee_negative_inf, ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_ncx2, only : &
        ncx2_pdf, &
        ncx2_logpdf, &
        ncx2_cdf, &
        ncx2_sf, &
        ncx2_logcdf, &
        ncx2_logsf, &
        ncx2_ppf, &
        ncx2_isf
    use scifort_c_api_generated_ncx2, only : &
        scifort_ncx2_pdf_vec_f64, &
        scifort_ncx2_pdf_elementwise_f64, &
        scifort_ncx2_logpdf_f64, &
        scifort_ncx2_logpdf_vec_f64, &
        scifort_ncx2_logpdf_elementwise_f64, &
        scifort_ncx2_cdf_vec_f64, &
        scifort_ncx2_cdf_elementwise_f64, &
        scifort_ncx2_sf_f64, &
        scifort_ncx2_sf_vec_f64, &
        scifort_ncx2_sf_elementwise_f64, &
        scifort_ncx2_logcdf_f64, &
        scifort_ncx2_logcdf_vec_f64, &
        scifort_ncx2_logcdf_elementwise_f64, &
        scifort_ncx2_logsf_f64, &
        scifort_ncx2_logsf_vec_f64, &
        scifort_ncx2_logsf_elementwise_f64, &
        scifort_ncx2_ppf_vec_f64, &
        scifort_ncx2_ppf_elementwise_f64, &
        scifort_ncx2_isf_f64, &
        scifort_ncx2_isf_vec_f64, &
        scifort_ncx2_isf_elementwise_f64
    use scifort_ncf, only : &
        ncf_pdf, &
        ncf_logpdf, &
        ncf_cdf, &
        ncf_sf, &
        ncf_logcdf, &
        ncf_logsf, &
        ncf_ppf, &
        ncf_isf
    use scifort_c_api_generated_ncf, only : &
        scifort_ncf_pdf_vec_f64, &
        scifort_ncf_pdf_elementwise_f64, &
        scifort_ncf_logpdf_f64, &
        scifort_ncf_logpdf_vec_f64, &
        scifort_ncf_logpdf_elementwise_f64, &
        scifort_ncf_cdf_vec_f64, &
        scifort_ncf_cdf_elementwise_f64, &
        scifort_ncf_sf_f64, &
        scifort_ncf_sf_vec_f64, &
        scifort_ncf_sf_elementwise_f64, &
        scifort_ncf_logcdf_f64, &
        scifort_ncf_logcdf_vec_f64, &
        scifort_ncf_logcdf_elementwise_f64, &
        scifort_ncf_logsf_f64, &
        scifort_ncf_logsf_vec_f64, &
        scifort_ncf_logsf_elementwise_f64, &
        scifort_ncf_ppf_vec_f64, &
        scifort_ncf_ppf_elementwise_f64, &
        scifort_ncf_isf_f64, &
        scifort_ncf_isf_vec_f64, &
        scifort_ncf_isf_elementwise_f64
    use scifort_nct, only : &
        nct_pdf, &
        nct_logpdf, &
        nct_cdf, &
        nct_sf, &
        nct_logcdf, &
        nct_logsf, &
        nct_ppf, &
        nct_isf
    use scifort_c_api_generated_nct, only : &
        scifort_nct_pdf_vec_f64, &
        scifort_nct_pdf_elementwise_f64, &
        scifort_nct_logpdf_f64, &
        scifort_nct_logpdf_vec_f64, &
        scifort_nct_logpdf_elementwise_f64, &
        scifort_nct_cdf_vec_f64, &
        scifort_nct_cdf_elementwise_f64, &
        scifort_nct_sf_f64, &
        scifort_nct_sf_vec_f64, &
        scifort_nct_sf_elementwise_f64, &
        scifort_nct_logcdf_f64, &
        scifort_nct_logcdf_vec_f64, &
        scifort_nct_logcdf_elementwise_f64, &
        scifort_nct_logsf_f64, &
        scifort_nct_logsf_vec_f64, &
        scifort_nct_logsf_elementwise_f64, &
        scifort_nct_ppf_vec_f64, &
        scifort_nct_ppf_elementwise_f64, &
        scifort_nct_isf_f64, &
        scifort_nct_isf_vec_f64, &
        scifort_nct_isf_elementwise_f64
    use scifort_geninvgauss, only : &
        geninvgauss_pdf, &
        geninvgauss_logpdf, &
        geninvgauss_cdf, &
        geninvgauss_sf, &
        geninvgauss_logcdf, &
        geninvgauss_logsf, &
        geninvgauss_ppf, &
        geninvgauss_isf
    use scifort_c_api_generated_geninvgauss, only : &
        scifort_geninvgauss_pdf_vec_f64, &
        scifort_geninvgauss_pdf_elementwise_f64, &
        scifort_geninvgauss_logpdf_f64, &
        scifort_geninvgauss_logpdf_vec_f64, &
        scifort_geninvgauss_logpdf_elementwise_f64, &
        scifort_geninvgauss_cdf_vec_f64, &
        scifort_geninvgauss_cdf_elementwise_f64, &
        scifort_geninvgauss_sf_f64, &
        scifort_geninvgauss_sf_vec_f64, &
        scifort_geninvgauss_sf_elementwise_f64, &
        scifort_geninvgauss_logcdf_f64, &
        scifort_geninvgauss_logcdf_vec_f64, &
        scifort_geninvgauss_logcdf_elementwise_f64, &
        scifort_geninvgauss_logsf_f64, &
        scifort_geninvgauss_logsf_vec_f64, &
        scifort_geninvgauss_logsf_elementwise_f64, &
        scifort_geninvgauss_ppf_vec_f64, &
        scifort_geninvgauss_ppf_elementwise_f64, &
        scifort_geninvgauss_isf_f64, &
        scifort_geninvgauss_isf_vec_f64, &
        scifort_geninvgauss_isf_elementwise_f64
    use scifort_norminvgauss, only : &
        norminvgauss_pdf, &
        norminvgauss_logpdf, &
        norminvgauss_cdf, &
        norminvgauss_sf, &
        norminvgauss_logcdf, &
        norminvgauss_logsf, &
        norminvgauss_ppf, &
        norminvgauss_isf
    use scifort_c_api_generated_norminvgauss, only : &
        scifort_norminvgauss_pdf_vec_f64, &
        scifort_norminvgauss_pdf_elementwise_f64, &
        scifort_norminvgauss_logpdf_f64, &
        scifort_norminvgauss_logpdf_vec_f64, &
        scifort_norminvgauss_logpdf_elementwise_f64, &
        scifort_norminvgauss_cdf_vec_f64, &
        scifort_norminvgauss_cdf_elementwise_f64, &
        scifort_norminvgauss_sf_f64, &
        scifort_norminvgauss_sf_vec_f64, &
        scifort_norminvgauss_sf_elementwise_f64, &
        scifort_norminvgauss_logcdf_f64, &
        scifort_norminvgauss_logcdf_vec_f64, &
        scifort_norminvgauss_logcdf_elementwise_f64, &
        scifort_norminvgauss_logsf_f64, &
        scifort_norminvgauss_logsf_vec_f64, &
        scifort_norminvgauss_logsf_elementwise_f64, &
        scifort_norminvgauss_ppf_vec_f64, &
        scifort_norminvgauss_ppf_elementwise_f64, &
        scifort_norminvgauss_isf_f64, &
        scifort_norminvgauss_isf_vec_f64, &
        scifort_norminvgauss_isf_elementwise_f64
    use scifort_genhyperbolic, only : &
        genhyperbolic_pdf, &
        genhyperbolic_logpdf, &
        genhyperbolic_cdf, &
        genhyperbolic_sf, &
        genhyperbolic_logcdf, &
        genhyperbolic_logsf, &
        genhyperbolic_ppf, &
        genhyperbolic_isf
    use scifort_c_api_generated_genhyperbolic, only : &
        scifort_genhyperbolic_pdf_vec_f64, &
        scifort_genhyperbolic_pdf_elementwise_f64, &
        scifort_genhyperbolic_logpdf_f64, &
        scifort_genhyperbolic_logpdf_vec_f64, &
        scifort_genhyperbolic_logpdf_elementwise_f64, &
        scifort_genhyperbolic_cdf_vec_f64, &
        scifort_genhyperbolic_cdf_elementwise_f64, &
        scifort_genhyperbolic_sf_f64, &
        scifort_genhyperbolic_sf_vec_f64, &
        scifort_genhyperbolic_sf_elementwise_f64, &
        scifort_genhyperbolic_logcdf_f64, &
        scifort_genhyperbolic_logcdf_vec_f64, &
        scifort_genhyperbolic_logcdf_elementwise_f64, &
        scifort_genhyperbolic_logsf_f64, &
        scifort_genhyperbolic_logsf_vec_f64, &
        scifort_genhyperbolic_logsf_elementwise_f64, &
        scifort_genhyperbolic_ppf_vec_f64, &
        scifort_genhyperbolic_ppf_elementwise_f64, &
        scifort_genhyperbolic_isf_f64, &
        scifort_genhyperbolic_isf_vec_f64, &
        scifort_genhyperbolic_isf_elementwise_f64
    use scifort_gausshyper, only : &
        gausshyper_pdf, &
        gausshyper_logpdf, &
        gausshyper_cdf, &
        gausshyper_sf, &
        gausshyper_logcdf, &
        gausshyper_logsf, &
        gausshyper_ppf, &
        gausshyper_isf
    use scifort_c_api_generated_gausshyper, only : &
        scifort_gausshyper_pdf_vec_f64, &
        scifort_gausshyper_pdf_elementwise_f64, &
        scifort_gausshyper_logpdf_f64, &
        scifort_gausshyper_logpdf_vec_f64, &
        scifort_gausshyper_logpdf_elementwise_f64, &
        scifort_gausshyper_cdf_vec_f64, &
        scifort_gausshyper_cdf_elementwise_f64, &
        scifort_gausshyper_sf_f64, &
        scifort_gausshyper_sf_vec_f64, &
        scifort_gausshyper_sf_elementwise_f64, &
        scifort_gausshyper_logcdf_f64, &
        scifort_gausshyper_logcdf_vec_f64, &
        scifort_gausshyper_logcdf_elementwise_f64, &
        scifort_gausshyper_logsf_f64, &
        scifort_gausshyper_logsf_vec_f64, &
        scifort_gausshyper_logsf_elementwise_f64, &
        scifort_gausshyper_ppf_vec_f64, &
        scifort_gausshyper_ppf_elementwise_f64, &
        scifort_gausshyper_isf_f64, &
        scifort_gausshyper_isf_vec_f64, &
        scifort_gausshyper_isf_elementwise_f64
    use scifort_levy_stable, only : &
        levy_stable_pdf, &
        levy_stable_logpdf, &
        levy_stable_cdf, &
        levy_stable_sf, &
        levy_stable_logcdf, &
        levy_stable_logsf, &
        levy_stable_ppf, &
        levy_stable_isf
    use scifort_c_api_generated_levy_stable, only : &
        scifort_levy_stable_pdf_vec_f64, &
        scifort_levy_stable_pdf_elementwise_f64, &
        scifort_levy_stable_logpdf_f64, &
        scifort_levy_stable_logpdf_vec_f64, &
        scifort_levy_stable_logpdf_elementwise_f64, &
        scifort_levy_stable_cdf_vec_f64, &
        scifort_levy_stable_cdf_elementwise_f64, &
        scifort_levy_stable_sf_f64, &
        scifort_levy_stable_sf_vec_f64, &
        scifort_levy_stable_sf_elementwise_f64, &
        scifort_levy_stable_logcdf_f64, &
        scifort_levy_stable_logcdf_vec_f64, &
        scifort_levy_stable_logcdf_elementwise_f64, &
        scifort_levy_stable_logsf_f64, &
        scifort_levy_stable_logsf_vec_f64, &
        scifort_levy_stable_logsf_elementwise_f64, &
        scifort_levy_stable_ppf_vec_f64, &
        scifort_levy_stable_ppf_elementwise_f64, &
        scifort_levy_stable_isf_f64, &
        scifort_levy_stable_isf_vec_f64, &
        scifort_levy_stable_isf_elementwise_f64
    use scifort_studentized_range, only : &
        studentized_range_pdf, &
        studentized_range_logpdf, &
        studentized_range_cdf, &
        studentized_range_sf, &
        studentized_range_logcdf, &
        studentized_range_logsf, &
        studentized_range_ppf, &
        studentized_range_isf
    use scifort_c_api_generated_studentized_range, only : &
        scifort_studentized_range_pdf_vec_f64, &
        scifort_studentized_range_pdf_elementwise_f64, &
        scifort_studentized_range_logpdf_f64, &
        scifort_studentized_range_logpdf_vec_f64, &
        scifort_studentized_range_logpdf_elementwise_f64, &
        scifort_studentized_range_cdf_vec_f64, &
        scifort_studentized_range_cdf_elementwise_f64, &
        scifort_studentized_range_sf_f64, &
        scifort_studentized_range_sf_vec_f64, &
        scifort_studentized_range_sf_elementwise_f64, &
        scifort_studentized_range_logcdf_f64, &
        scifort_studentized_range_logcdf_vec_f64, &
        scifort_studentized_range_logcdf_elementwise_f64, &
        scifort_studentized_range_logsf_f64, &
        scifort_studentized_range_logsf_vec_f64, &
        scifort_studentized_range_logsf_elementwise_f64, &
        scifort_studentized_range_ppf_vec_f64, &
        scifort_studentized_range_ppf_elementwise_f64, &
        scifort_studentized_range_isf_f64, &
        scifort_studentized_range_isf_vec_f64, &
        scifort_studentized_range_isf_elementwise_f64
    implicit none
    interface
        function scifort_ncx2_pdf_f64( &
            x, df, nc, loc, scale) result(y) &
            bind(c,name="scifort_ncx2_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: df !! positive degrees of freedom
            real(c_double), value, intent(in) :: nc !! nonnegative noncentrality parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_ncx2_pdf_f64
        function scifort_ncx2_cdf_f64( &
            x, df, nc, loc, scale) result(y) &
            bind(c,name="scifort_ncx2_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: df !! positive degrees of freedom
            real(c_double), value, intent(in) :: nc !! nonnegative noncentrality parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_ncx2_cdf_f64
        function scifort_ncx2_ppf_f64( &
            q, df, nc, loc, scale) result(y) &
            bind(c,name="scifort_ncx2_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: df !! positive degrees of freedom
            real(c_double), value, intent(in) :: nc !! nonnegative noncentrality parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_ncx2_ppf_f64
        function scifort_ncf_pdf_f64( &
            x, dfn, dfd, nc, loc, scale) result(y) &
            bind(c,name="scifort_ncf_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: dfn !! positive numerator degrees of freedom
            real(c_double), value, intent(in) :: dfd !! positive denominator degrees of freedom
            real(c_double), value, intent(in) :: nc !! nonnegative noncentrality parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_ncf_pdf_f64
        function scifort_ncf_cdf_f64( &
            x, dfn, dfd, nc, loc, scale) result(y) &
            bind(c,name="scifort_ncf_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: dfn !! positive numerator degrees of freedom
            real(c_double), value, intent(in) :: dfd !! positive denominator degrees of freedom
            real(c_double), value, intent(in) :: nc !! nonnegative noncentrality parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_ncf_cdf_f64
        function scifort_ncf_ppf_f64( &
            q, dfn, dfd, nc, loc, scale) result(y) &
            bind(c,name="scifort_ncf_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: dfn !! positive numerator degrees of freedom
            real(c_double), value, intent(in) :: dfd !! positive denominator degrees of freedom
            real(c_double), value, intent(in) :: nc !! nonnegative noncentrality parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_ncf_ppf_f64
        function scifort_nct_pdf_f64( &
            x, df, nc, loc, scale) result(y) &
            bind(c,name="scifort_nct_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: df !! positive degrees of freedom; +infinity gives a shifted normal
            real(c_double), value, intent(in) :: nc !! finite noncentrality parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_nct_pdf_f64
        function scifort_nct_cdf_f64( &
            x, df, nc, loc, scale) result(y) &
            bind(c,name="scifort_nct_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: df !! positive degrees of freedom; +infinity gives a shifted normal
            real(c_double), value, intent(in) :: nc !! finite noncentrality parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_nct_cdf_f64
        function scifort_nct_ppf_f64( &
            q, df, nc, loc, scale) result(y) &
            bind(c,name="scifort_nct_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: df !! positive degrees of freedom; +infinity gives a shifted normal
            real(c_double), value, intent(in) :: nc !! finite noncentrality parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_nct_ppf_f64
        function scifort_geninvgauss_pdf_f64( &
            x, p, b, loc, scale) result(y) &
            bind(c,name="scifort_geninvgauss_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: p !! real shape parameter
            real(c_double), value, intent(in) :: b !! strictly positive shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_geninvgauss_pdf_f64
        function scifort_geninvgauss_cdf_f64( &
            x, p, b, loc, scale) result(y) &
            bind(c,name="scifort_geninvgauss_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: p !! real shape parameter
            real(c_double), value, intent(in) :: b !! strictly positive shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_geninvgauss_cdf_f64
        function scifort_geninvgauss_ppf_f64( &
            q, p, b, loc, scale) result(y) &
            bind(c,name="scifort_geninvgauss_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: p !! real shape parameter
            real(c_double), value, intent(in) :: b !! strictly positive shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_geninvgauss_ppf_f64
        function scifort_norminvgauss_pdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_norminvgauss_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive tail shape with abs(b) < a
            real(c_double), value, intent(in) :: b !! skew shape satisfying abs(b) < a
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_norminvgauss_pdf_f64
        function scifort_norminvgauss_cdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_norminvgauss_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive tail shape with abs(b) < a
            real(c_double), value, intent(in) :: b !! skew shape satisfying abs(b) < a
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_norminvgauss_cdf_f64
        function scifort_norminvgauss_ppf_f64( &
            q, a, b, loc, scale) result(y) &
            bind(c,name="scifort_norminvgauss_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! positive tail shape with abs(b) < a
            real(c_double), value, intent(in) :: b !! skew shape satisfying abs(b) < a
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_norminvgauss_ppf_f64
        function scifort_genhyperbolic_pdf_f64( &
            x, p, a, b, loc, scale) result(y) &
            bind(c,name="scifort_genhyperbolic_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: p !! real tail shape parameter
            real(c_double), value, intent(in) :: a !! positive shape parameter
            real(c_double), value, intent(in) :: b !! skew shape constrained by a and p
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genhyperbolic_pdf_f64
        function scifort_genhyperbolic_cdf_f64( &
            x, p, a, b, loc, scale) result(y) &
            bind(c,name="scifort_genhyperbolic_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: p !! real tail shape parameter
            real(c_double), value, intent(in) :: a !! positive shape parameter
            real(c_double), value, intent(in) :: b !! skew shape constrained by a and p
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genhyperbolic_cdf_f64
        function scifort_genhyperbolic_ppf_f64( &
            q, p, a, b, loc, scale) result(y) &
            bind(c,name="scifort_genhyperbolic_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: p !! real tail shape parameter
            real(c_double), value, intent(in) :: a !! positive shape parameter
            real(c_double), value, intent(in) :: b !! skew shape constrained by a and p
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genhyperbolic_ppf_f64
        function scifort_gausshyper_pdf_f64( &
            x, a, b, c, z, loc, scale) result(y) &
            bind(c,name="scifort_gausshyper_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive first beta-shape parameter
            real(c_double), value, intent(in) :: b !! positive second beta-shape parameter
            real(c_double), value, intent(in) :: c !! finite hypergeometric tilt exponent
            real(c_double), value, intent(in) :: z !! finite tilt parameter greater than -1
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_gausshyper_pdf_f64
        function scifort_gausshyper_cdf_f64( &
            x, a, b, c, z, loc, scale) result(y) &
            bind(c,name="scifort_gausshyper_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive first beta-shape parameter
            real(c_double), value, intent(in) :: b !! positive second beta-shape parameter
            real(c_double), value, intent(in) :: c !! finite hypergeometric tilt exponent
            real(c_double), value, intent(in) :: z !! finite tilt parameter greater than -1
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_gausshyper_cdf_f64
        function scifort_gausshyper_ppf_f64( &
            q, a, b, c, z, loc, scale) result(y) &
            bind(c,name="scifort_gausshyper_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! positive first beta-shape parameter
            real(c_double), value, intent(in) :: b !! positive second beta-shape parameter
            real(c_double), value, intent(in) :: c !! finite hypergeometric tilt exponent
            real(c_double), value, intent(in) :: z !! finite tilt parameter greater than -1
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_gausshyper_ppf_f64
        function scifort_levy_stable_pdf_f64( &
            x, alpha, beta, loc, scale) result(y) &
            bind(c,name="scifort_levy_stable_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: alpha !! stability shape parameter in (0,2]
            real(c_double), value, intent(in) :: beta !! skewness shape parameter in [-1,1]
            real(c_double), value, intent(in) :: loc !! S1 location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_levy_stable_pdf_f64
        function scifort_levy_stable_cdf_f64( &
            x, alpha, beta, loc, scale) result(y) &
            bind(c,name="scifort_levy_stable_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: alpha !! stability shape parameter in (0,2]
            real(c_double), value, intent(in) :: beta !! skewness shape parameter in [-1,1]
            real(c_double), value, intent(in) :: loc !! S1 location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_levy_stable_cdf_f64
        function scifort_levy_stable_ppf_f64( &
            q, alpha, beta, loc, scale) result(y) &
            bind(c,name="scifort_levy_stable_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: alpha !! stability shape parameter in (0,2]
            real(c_double), value, intent(in) :: beta !! skewness shape parameter in [-1,1]
            real(c_double), value, intent(in) :: loc !! S1 location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_levy_stable_ppf_f64
        function scifort_studentized_range_pdf_f64( &
            x, k, df, loc, scale) result(y) &
            bind(c,name="scifort_studentized_range_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: k !! number-of-means shape parameter, > 1
            real(c_double), value, intent(in) :: df !! degrees of freedom, > 0
            real(c_double), value, intent(in) :: loc !! lower support location
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_studentized_range_pdf_f64
        function scifort_studentized_range_cdf_f64( &
            x, k, df, loc, scale) result(y) &
            bind(c,name="scifort_studentized_range_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: k !! number-of-means shape parameter, > 1
            real(c_double), value, intent(in) :: df !! degrees of freedom, > 0
            real(c_double), value, intent(in) :: loc !! lower support location
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_studentized_range_cdf_f64
        function scifort_studentized_range_ppf_f64( &
            q, k, df, loc, scale) result(y) &
            bind(c,name="scifort_studentized_range_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: k !! number-of-means shape parameter, > 1
            real(c_double), value, intent(in) :: df !! degrees of freedom, > 0
            real(c_double), value, intent(in) :: loc !! lower support location
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_studentized_range_ppf_f64
    end interface
    real(dp), target :: x(8), actual(8), locations(8), scales(8), shapes(8,4)
    real(dp) :: expected(8), scalar, nan, posinf, neginf
    integer(c_int) :: status
    integer :: i, cases = 0
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    posinf = ieee_value(0.0_dp, ieee_positive_inf)
    neginf = ieee_value(0.0_dp, ieee_negative_inf)

    ! ncx2_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = ncx2_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_ncx2_pdf_f64( &
        x(i), 3.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('ncx2_pdf scalar', expected(i), scalar)
    end do
    call scifort_ncx2_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('ncx2_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = ncx2_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_ncx2_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('ncx2_pdf elementwise')
    ! ncx2_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = ncx2_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_ncx2_logpdf_f64( &
        x(i), 3.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('ncx2_logpdf scalar', expected(i), scalar)
    end do
    call scifort_ncx2_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('ncx2_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = ncx2_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_ncx2_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('ncx2_logpdf elementwise')
    ! ncx2_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = ncx2_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_ncx2_cdf_f64( &
        x(i), 3.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('ncx2_cdf scalar', expected(i), scalar)
    end do
    call scifort_ncx2_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('ncx2_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = ncx2_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_ncx2_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('ncx2_cdf elementwise')
    ! ncx2_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = ncx2_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_ncx2_sf_f64( &
        x(i), 3.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('ncx2_sf scalar', expected(i), scalar)
    end do
    call scifort_ncx2_sf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('ncx2_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = ncx2_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_ncx2_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('ncx2_sf elementwise')
    ! ncx2_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = ncx2_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_ncx2_logcdf_f64( &
        x(i), 3.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('ncx2_logcdf scalar', expected(i), scalar)
    end do
    call scifort_ncx2_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('ncx2_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = ncx2_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_ncx2_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('ncx2_logcdf elementwise')
    ! ncx2_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = ncx2_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_ncx2_logsf_f64( &
        x(i), 3.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('ncx2_logsf scalar', expected(i), scalar)
    end do
    call scifort_ncx2_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('ncx2_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = ncx2_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_ncx2_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('ncx2_logsf elementwise')
    ! ncx2_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = ncx2_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_ncx2_ppf_f64( &
        x(i), 3.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('ncx2_ppf scalar', expected(i), scalar)
    end do
    call scifort_ncx2_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('ncx2_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = ncx2_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_ncx2_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('ncx2_ppf elementwise')
    ! ncx2_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = ncx2_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_ncx2_isf_f64( &
        x(i), 3.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('ncx2_isf scalar', expected(i), scalar)
    end do
    call scifort_ncx2_isf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('ncx2_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = ncx2_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_ncx2_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('ncx2_isf elementwise')
    ! ncf_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 4.0_dp
    shapes(:,2) = 5.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = ncf_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_ncf_pdf_f64( &
        x(i), 4.0_dp, 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ncf_pdf scalar', expected(i), scalar)
    end do
    call scifort_ncf_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 4.0_dp, &
        5.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('ncf_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = ncf_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_ncf_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('ncf_pdf elementwise')
    ! ncf_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 4.0_dp
    shapes(:,2) = 5.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = ncf_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_ncf_logpdf_f64( &
        x(i), 4.0_dp, 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ncf_logpdf scalar', expected(i), scalar)
    end do
    call scifort_ncf_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 4.0_dp, &
        5.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('ncf_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = ncf_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_ncf_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('ncf_logpdf elementwise')
    ! ncf_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 4.0_dp
    shapes(:,2) = 5.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = ncf_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_ncf_cdf_f64( &
        x(i), 4.0_dp, 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ncf_cdf scalar', expected(i), scalar)
    end do
    call scifort_ncf_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 4.0_dp, &
        5.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('ncf_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = ncf_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_ncf_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('ncf_cdf elementwise')
    ! ncf_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 4.0_dp
    shapes(:,2) = 5.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = ncf_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_ncf_sf_f64( &
        x(i), 4.0_dp, 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ncf_sf scalar', expected(i), scalar)
    end do
    call scifort_ncf_sf_vec_f64( &
        8_c_size_t, c_loc(x), 4.0_dp, &
        5.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('ncf_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = ncf_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_ncf_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('ncf_sf elementwise')
    ! ncf_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 4.0_dp
    shapes(:,2) = 5.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = ncf_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_ncf_logcdf_f64( &
        x(i), 4.0_dp, 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ncf_logcdf scalar', expected(i), scalar)
    end do
    call scifort_ncf_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 4.0_dp, &
        5.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('ncf_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = ncf_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_ncf_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('ncf_logcdf elementwise')
    ! ncf_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 4.0_dp
    shapes(:,2) = 5.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = ncf_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_ncf_logsf_f64( &
        x(i), 4.0_dp, 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ncf_logsf scalar', expected(i), scalar)
    end do
    call scifort_ncf_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 4.0_dp, &
        5.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('ncf_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = ncf_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_ncf_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('ncf_logsf elementwise')
    ! ncf_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 4.0_dp
    shapes(:,2) = 5.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = ncf_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_ncf_ppf_f64( &
        x(i), 4.0_dp, 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ncf_ppf scalar', expected(i), scalar)
    end do
    call scifort_ncf_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 4.0_dp, &
        5.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('ncf_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = ncf_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_ncf_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('ncf_ppf elementwise')
    ! ncf_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 4.0_dp
    shapes(:,2) = 5.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = ncf_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_ncf_isf_f64( &
        x(i), 4.0_dp, 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ncf_isf scalar', expected(i), scalar)
    end do
    call scifort_ncf_isf_vec_f64( &
        8_c_size_t, c_loc(x), 4.0_dp, &
        5.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('ncf_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = ncf_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_ncf_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('ncf_isf elementwise')
    ! nct_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 5.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = nct_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_nct_pdf_f64( &
        x(i), 5.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('nct_pdf scalar', expected(i), scalar)
    end do
    call scifort_nct_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('nct_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = nct_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_nct_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('nct_pdf elementwise')
    ! nct_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 5.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = nct_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_nct_logpdf_f64( &
        x(i), 5.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('nct_logpdf scalar', expected(i), scalar)
    end do
    call scifort_nct_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('nct_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = nct_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_nct_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('nct_logpdf elementwise')
    ! nct_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 5.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = nct_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_nct_cdf_f64( &
        x(i), 5.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('nct_cdf scalar', expected(i), scalar)
    end do
    call scifort_nct_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('nct_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = nct_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_nct_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('nct_cdf elementwise')
    ! nct_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 5.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = nct_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_nct_sf_f64( &
        x(i), 5.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('nct_sf scalar', expected(i), scalar)
    end do
    call scifort_nct_sf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('nct_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = nct_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_nct_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('nct_sf elementwise')
    ! nct_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 5.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = nct_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_nct_logcdf_f64( &
        x(i), 5.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('nct_logcdf scalar', expected(i), scalar)
    end do
    call scifort_nct_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('nct_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = nct_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_nct_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('nct_logcdf elementwise')
    ! nct_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 5.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = nct_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_nct_logsf_f64( &
        x(i), 5.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('nct_logsf scalar', expected(i), scalar)
    end do
    call scifort_nct_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('nct_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = nct_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_nct_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('nct_logsf elementwise')
    ! nct_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 5.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = nct_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_nct_ppf_f64( &
        x(i), 5.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('nct_ppf scalar', expected(i), scalar)
    end do
    call scifort_nct_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('nct_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = nct_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_nct_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('nct_ppf elementwise')
    ! nct_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 5.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = nct_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_nct_isf_f64( &
        x(i), 5.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('nct_isf scalar', expected(i), scalar)
    end do
    call scifort_nct_isf_vec_f64( &
        8_c_size_t, c_loc(x), 5.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('nct_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = nct_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_nct_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('nct_isf elementwise')
    ! geninvgauss_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = geninvgauss_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_geninvgauss_pdf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('geninvgauss_pdf scalar', expected(i), scalar)
    end do
    call scifort_geninvgauss_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('geninvgauss_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = geninvgauss_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_geninvgauss_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('geninvgauss_pdf elementwise')
    ! geninvgauss_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = geninvgauss_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_geninvgauss_logpdf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('geninvgauss_logpdf scalar', expected(i), scalar)
    end do
    call scifort_geninvgauss_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('geninvgauss_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = geninvgauss_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_geninvgauss_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('geninvgauss_logpdf elementwise')
    ! geninvgauss_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = geninvgauss_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_geninvgauss_cdf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('geninvgauss_cdf scalar', expected(i), scalar)
    end do
    call scifort_geninvgauss_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('geninvgauss_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = geninvgauss_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_geninvgauss_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('geninvgauss_cdf elementwise')
    ! geninvgauss_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = geninvgauss_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_geninvgauss_sf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('geninvgauss_sf scalar', expected(i), scalar)
    end do
    call scifort_geninvgauss_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('geninvgauss_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = geninvgauss_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_geninvgauss_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('geninvgauss_sf elementwise')
    ! geninvgauss_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = geninvgauss_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_geninvgauss_logcdf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('geninvgauss_logcdf scalar', expected(i), scalar)
    end do
    call scifort_geninvgauss_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('geninvgauss_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = geninvgauss_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_geninvgauss_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('geninvgauss_logcdf elementwise')
    ! geninvgauss_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = geninvgauss_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_geninvgauss_logsf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('geninvgauss_logsf scalar', expected(i), scalar)
    end do
    call scifort_geninvgauss_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('geninvgauss_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = geninvgauss_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_geninvgauss_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('geninvgauss_logsf elementwise')
    ! geninvgauss_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = geninvgauss_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_geninvgauss_ppf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('geninvgauss_ppf scalar', expected(i), scalar)
    end do
    call scifort_geninvgauss_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('geninvgauss_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = geninvgauss_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_geninvgauss_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('geninvgauss_ppf elementwise')
    ! geninvgauss_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = geninvgauss_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_geninvgauss_isf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('geninvgauss_isf scalar', expected(i), scalar)
    end do
    call scifort_geninvgauss_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('geninvgauss_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = geninvgauss_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_geninvgauss_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('geninvgauss_isf elementwise')
    ! norminvgauss_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = norminvgauss_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_norminvgauss_pdf_f64( &
        x(i), 2.0_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('norminvgauss_pdf scalar', expected(i), scalar)
    end do
    call scifort_norminvgauss_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('norminvgauss_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = norminvgauss_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_norminvgauss_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('norminvgauss_pdf elementwise')
    ! norminvgauss_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = norminvgauss_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_norminvgauss_logpdf_f64( &
        x(i), 2.0_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('norminvgauss_logpdf scalar', expected(i), scalar)
    end do
    call scifort_norminvgauss_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('norminvgauss_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = norminvgauss_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_norminvgauss_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('norminvgauss_logpdf elementwise')
    ! norminvgauss_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = norminvgauss_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_norminvgauss_cdf_f64( &
        x(i), 2.0_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('norminvgauss_cdf scalar', expected(i), scalar)
    end do
    call scifort_norminvgauss_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('norminvgauss_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = norminvgauss_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_norminvgauss_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('norminvgauss_cdf elementwise')
    ! norminvgauss_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = norminvgauss_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_norminvgauss_sf_f64( &
        x(i), 2.0_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('norminvgauss_sf scalar', expected(i), scalar)
    end do
    call scifort_norminvgauss_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('norminvgauss_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = norminvgauss_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_norminvgauss_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('norminvgauss_sf elementwise')
    ! norminvgauss_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = norminvgauss_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_norminvgauss_logcdf_f64( &
        x(i), 2.0_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('norminvgauss_logcdf scalar', expected(i), scalar)
    end do
    call scifort_norminvgauss_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('norminvgauss_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = norminvgauss_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_norminvgauss_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('norminvgauss_logcdf elementwise')
    ! norminvgauss_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = norminvgauss_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_norminvgauss_logsf_f64( &
        x(i), 2.0_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('norminvgauss_logsf scalar', expected(i), scalar)
    end do
    call scifort_norminvgauss_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('norminvgauss_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = norminvgauss_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_norminvgauss_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('norminvgauss_logsf elementwise')
    ! norminvgauss_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = norminvgauss_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_norminvgauss_ppf_f64( &
        x(i), 2.0_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('norminvgauss_ppf scalar', expected(i), scalar)
    end do
    call scifort_norminvgauss_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('norminvgauss_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = norminvgauss_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_norminvgauss_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('norminvgauss_ppf elementwise')
    ! norminvgauss_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = norminvgauss_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_norminvgauss_isf_f64( &
        x(i), 2.0_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('norminvgauss_isf scalar', expected(i), scalar)
    end do
    call scifort_norminvgauss_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('norminvgauss_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = norminvgauss_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_norminvgauss_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('norminvgauss_isf elementwise')
    ! genhyperbolic_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 0.3_dp
    do i=1,8
        expected(i) = genhyperbolic_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genhyperbolic_pdf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhyperbolic_pdf scalar', expected(i), scalar)
    end do
    call scifort_genhyperbolic_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.3_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genhyperbolic_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genhyperbolic_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genhyperbolic_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genhyperbolic_pdf elementwise')
    ! genhyperbolic_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 0.3_dp
    do i=1,8
        expected(i) = genhyperbolic_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genhyperbolic_logpdf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhyperbolic_logpdf scalar', expected(i), scalar)
    end do
    call scifort_genhyperbolic_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.3_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genhyperbolic_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genhyperbolic_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genhyperbolic_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genhyperbolic_logpdf elementwise')
    ! genhyperbolic_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 0.3_dp
    do i=1,8
        expected(i) = genhyperbolic_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genhyperbolic_cdf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhyperbolic_cdf scalar', expected(i), scalar)
    end do
    call scifort_genhyperbolic_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.3_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genhyperbolic_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genhyperbolic_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genhyperbolic_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genhyperbolic_cdf elementwise')
    ! genhyperbolic_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 0.3_dp
    do i=1,8
        expected(i) = genhyperbolic_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genhyperbolic_sf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhyperbolic_sf scalar', expected(i), scalar)
    end do
    call scifort_genhyperbolic_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.3_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genhyperbolic_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genhyperbolic_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genhyperbolic_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genhyperbolic_sf elementwise')
    ! genhyperbolic_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 0.3_dp
    do i=1,8
        expected(i) = genhyperbolic_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genhyperbolic_logcdf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhyperbolic_logcdf scalar', expected(i), scalar)
    end do
    call scifort_genhyperbolic_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.3_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genhyperbolic_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genhyperbolic_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genhyperbolic_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genhyperbolic_logcdf elementwise')
    ! genhyperbolic_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 0.3_dp
    do i=1,8
        expected(i) = genhyperbolic_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genhyperbolic_logsf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhyperbolic_logsf scalar', expected(i), scalar)
    end do
    call scifort_genhyperbolic_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.3_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genhyperbolic_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genhyperbolic_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genhyperbolic_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genhyperbolic_logsf elementwise')
    ! genhyperbolic_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 0.3_dp
    do i=1,8
        expected(i) = genhyperbolic_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genhyperbolic_ppf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhyperbolic_ppf scalar', expected(i), scalar)
    end do
    call scifort_genhyperbolic_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.3_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genhyperbolic_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genhyperbolic_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genhyperbolic_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genhyperbolic_ppf elementwise')
    ! genhyperbolic_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 0.3_dp
    do i=1,8
        expected(i) = genhyperbolic_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genhyperbolic_isf_f64( &
        x(i), 0.5_dp, 2.0_dp, &
        0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhyperbolic_isf scalar', expected(i), scalar)
    end do
    call scifort_genhyperbolic_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        2.0_dp, 0.3_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genhyperbolic_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genhyperbolic_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genhyperbolic_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genhyperbolic_isf elementwise')
    ! gausshyper_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    shapes(:,3) = 0.5_dp
    shapes(:,4) = 0.4_dp
    do i=1,8
        expected(i) = gausshyper_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_gausshyper_pdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.5_dp, 0.4_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('gausshyper_pdf scalar', expected(i), scalar)
    end do
    call scifort_gausshyper_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.5_dp, 0.4_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('gausshyper_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = gausshyper_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_gausshyper_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('gausshyper_pdf elementwise')
    ! gausshyper_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    shapes(:,3) = 0.5_dp
    shapes(:,4) = 0.4_dp
    do i=1,8
        expected(i) = gausshyper_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_gausshyper_logpdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.5_dp, 0.4_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('gausshyper_logpdf scalar', expected(i), scalar)
    end do
    call scifort_gausshyper_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.5_dp, 0.4_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('gausshyper_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = gausshyper_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_gausshyper_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('gausshyper_logpdf elementwise')
    ! gausshyper_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    shapes(:,3) = 0.5_dp
    shapes(:,4) = 0.4_dp
    do i=1,8
        expected(i) = gausshyper_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_gausshyper_cdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.5_dp, 0.4_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('gausshyper_cdf scalar', expected(i), scalar)
    end do
    call scifort_gausshyper_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.5_dp, 0.4_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('gausshyper_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = gausshyper_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_gausshyper_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('gausshyper_cdf elementwise')
    ! gausshyper_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    shapes(:,3) = 0.5_dp
    shapes(:,4) = 0.4_dp
    do i=1,8
        expected(i) = gausshyper_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_gausshyper_sf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.5_dp, 0.4_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('gausshyper_sf scalar', expected(i), scalar)
    end do
    call scifort_gausshyper_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.5_dp, 0.4_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('gausshyper_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = gausshyper_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_gausshyper_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('gausshyper_sf elementwise')
    ! gausshyper_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    shapes(:,3) = 0.5_dp
    shapes(:,4) = 0.4_dp
    do i=1,8
        expected(i) = gausshyper_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_gausshyper_logcdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.5_dp, 0.4_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('gausshyper_logcdf scalar', expected(i), scalar)
    end do
    call scifort_gausshyper_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.5_dp, 0.4_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('gausshyper_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = gausshyper_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_gausshyper_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('gausshyper_logcdf elementwise')
    ! gausshyper_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    shapes(:,3) = 0.5_dp
    shapes(:,4) = 0.4_dp
    do i=1,8
        expected(i) = gausshyper_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_gausshyper_logsf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.5_dp, 0.4_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('gausshyper_logsf scalar', expected(i), scalar)
    end do
    call scifort_gausshyper_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.5_dp, 0.4_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('gausshyper_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = gausshyper_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_gausshyper_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('gausshyper_logsf elementwise')
    ! gausshyper_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    shapes(:,3) = 0.5_dp
    shapes(:,4) = 0.4_dp
    do i=1,8
        expected(i) = gausshyper_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_gausshyper_ppf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.5_dp, 0.4_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('gausshyper_ppf scalar', expected(i), scalar)
    end do
    call scifort_gausshyper_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.5_dp, 0.4_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('gausshyper_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = gausshyper_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_gausshyper_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('gausshyper_ppf elementwise')
    ! gausshyper_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    shapes(:,3) = 0.5_dp
    shapes(:,4) = 0.4_dp
    do i=1,8
        expected(i) = gausshyper_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_gausshyper_isf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.5_dp, 0.4_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('gausshyper_isf scalar', expected(i), scalar)
    end do
    call scifort_gausshyper_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.5_dp, 0.4_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('gausshyper_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = gausshyper_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_gausshyper_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('gausshyper_isf elementwise')
    ! levy_stable_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = levy_stable_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_levy_stable_pdf_f64( &
        x(i), 1.5_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('levy_stable_pdf scalar', expected(i), scalar)
    end do
    call scifort_levy_stable_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('levy_stable_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = levy_stable_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_levy_stable_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('levy_stable_pdf elementwise')
    ! levy_stable_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = levy_stable_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_levy_stable_logpdf_f64( &
        x(i), 1.5_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('levy_stable_logpdf scalar', expected(i), scalar)
    end do
    call scifort_levy_stable_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('levy_stable_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = levy_stable_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_levy_stable_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('levy_stable_logpdf elementwise')
    ! levy_stable_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = levy_stable_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_levy_stable_cdf_f64( &
        x(i), 1.5_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('levy_stable_cdf scalar', expected(i), scalar)
    end do
    call scifort_levy_stable_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('levy_stable_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = levy_stable_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_levy_stable_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('levy_stable_cdf elementwise')
    ! levy_stable_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = levy_stable_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_levy_stable_sf_f64( &
        x(i), 1.5_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('levy_stable_sf scalar', expected(i), scalar)
    end do
    call scifort_levy_stable_sf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('levy_stable_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = levy_stable_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_levy_stable_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('levy_stable_sf elementwise')
    ! levy_stable_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = levy_stable_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_levy_stable_logcdf_f64( &
        x(i), 1.5_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('levy_stable_logcdf scalar', expected(i), scalar)
    end do
    call scifort_levy_stable_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('levy_stable_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = levy_stable_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_levy_stable_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('levy_stable_logcdf elementwise')
    ! levy_stable_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = levy_stable_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_levy_stable_logsf_f64( &
        x(i), 1.5_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('levy_stable_logsf scalar', expected(i), scalar)
    end do
    call scifort_levy_stable_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('levy_stable_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = levy_stable_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_levy_stable_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('levy_stable_logsf elementwise')
    ! levy_stable_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = levy_stable_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_levy_stable_ppf_f64( &
        x(i), 1.5_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('levy_stable_ppf scalar', expected(i), scalar)
    end do
    call scifort_levy_stable_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('levy_stable_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = levy_stable_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_levy_stable_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('levy_stable_ppf elementwise')
    ! levy_stable_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 0.3_dp
    do i=1,8
        expected(i) = levy_stable_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_levy_stable_isf_f64( &
        x(i), 1.5_dp, 0.3_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('levy_stable_isf scalar', expected(i), scalar)
    end do
    call scifort_levy_stable_isf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        0.3_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('levy_stable_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = levy_stable_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_levy_stable_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('levy_stable_isf elementwise')
    ! studentized_range_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 10.0_dp
    do i=1,8
        expected(i) = studentized_range_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_studentized_range_pdf_f64( &
        x(i), 3.0_dp, 10.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('studentized_range_pdf scalar', expected(i), scalar)
    end do
    call scifort_studentized_range_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        10.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('studentized_range_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = studentized_range_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_studentized_range_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('studentized_range_pdf elementwise')
    ! studentized_range_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 10.0_dp
    do i=1,8
        expected(i) = studentized_range_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_studentized_range_logpdf_f64( &
        x(i), 3.0_dp, 10.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('studentized_range_logpdf scalar', expected(i), scalar)
    end do
    call scifort_studentized_range_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        10.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('studentized_range_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = studentized_range_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_studentized_range_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('studentized_range_logpdf elementwise')
    ! studentized_range_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 10.0_dp
    do i=1,8
        expected(i) = studentized_range_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_studentized_range_cdf_f64( &
        x(i), 3.0_dp, 10.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('studentized_range_cdf scalar', expected(i), scalar)
    end do
    call scifort_studentized_range_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        10.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('studentized_range_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = studentized_range_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_studentized_range_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('studentized_range_cdf elementwise')
    ! studentized_range_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 10.0_dp
    do i=1,8
        expected(i) = studentized_range_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_studentized_range_sf_f64( &
        x(i), 3.0_dp, 10.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('studentized_range_sf scalar', expected(i), scalar)
    end do
    call scifort_studentized_range_sf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        10.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('studentized_range_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = studentized_range_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_studentized_range_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('studentized_range_sf elementwise')
    ! studentized_range_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 10.0_dp
    do i=1,8
        expected(i) = studentized_range_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_studentized_range_logcdf_f64( &
        x(i), 3.0_dp, 10.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('studentized_range_logcdf scalar', expected(i), scalar)
    end do
    call scifort_studentized_range_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        10.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('studentized_range_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = studentized_range_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_studentized_range_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('studentized_range_logcdf elementwise')
    ! studentized_range_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 10.0_dp
    do i=1,8
        expected(i) = studentized_range_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_studentized_range_logsf_f64( &
        x(i), 3.0_dp, 10.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('studentized_range_logsf scalar', expected(i), scalar)
    end do
    call scifort_studentized_range_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        10.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('studentized_range_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = studentized_range_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_studentized_range_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('studentized_range_logsf elementwise')
    ! studentized_range_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 10.0_dp
    do i=1,8
        expected(i) = studentized_range_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_studentized_range_ppf_f64( &
        x(i), 3.0_dp, 10.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('studentized_range_ppf scalar', expected(i), scalar)
    end do
    call scifort_studentized_range_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        10.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('studentized_range_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = studentized_range_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_studentized_range_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('studentized_range_ppf elementwise')
    ! studentized_range_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 3.0_dp
    shapes(:,2) = 10.0_dp
    do i=1,8
        expected(i) = studentized_range_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_studentized_range_isf_f64( &
        x(i), 3.0_dp, 10.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('studentized_range_isf scalar', expected(i), scalar)
    end do
    call scifort_studentized_range_isf_vec_f64( &
        8_c_size_t, c_loc(x), 3.0_dp, &
        10.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('studentized_range_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = studentized_range_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_studentized_range_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('studentized_range_isf elementwise')
    print '(a,i0)', 'final probability native/C values: ', cases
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
end program test_final_probability_c_api
