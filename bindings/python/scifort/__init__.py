# SPDX-License-Identifier: MIT
"""SciFort distributions and statistical procedures through its binary64 C interface."""
from ._generated import API
from .censored import CensoredLikelihoods
from ._structured_matrices import STRUCTURED_GROUPS
from ._matrix_products import PRODUCT_GROUPS
from ._factor_edits import FACTOR_EDIT_GROUPS
from ._factor_maps import FACTOR_MAP_GROUPS
from ._structure_solves import STRUCTURE_SOLVE_GROUPS
from ._interpolative import INTERPOLATIVE_GROUPS
from ._matrixfree import MATRIXFREE_GROUPS
from .linalg import LinearAlgebra
from .fft import Transforms, FFT_GROUPS
from .signal import Signal, SIGNAL_GROUPS
from ._spectral import SPECTRAL_GROUPS, MULTIDIM_SPECTRAL_GROUPS
from ._inverse_stft import INVERSE_STFT_GROUPS
from ._streaming import STREAM_GROUPS
from ._short_time_fft import SHORT_TIME_FFT_GROUPS
from ._convolution import CONVOLUTION_GROUPS
from ._filtering import FILTERING_GROUPS
from ._signal_utilities import UTILITY_GROUPS
from ._filter_design import DESIGN_GROUPS
from ._state_space import STATE_GROUPS
from ._lti_frequency import FREQUENCY_GROUPS
from ._signal_tools import SIGNAL_TOOL_GROUPS, PolePlacementResult
from ._czt import CZT_GROUPS, CZTPlan, ZoomFFTPlan
from ._wavelets import WAVELET_GROUPS
from ._extrema_design import EXTREMA_DESIGN_GROUPS
from ._signal_splines import SIGNAL_SPLINE_GROUPS
from ._spatial_filters import SPATIAL_FILTER_GROUPS, WhittakerResult
from .ndimage import (NDIMAGE_GROUPS, NDImage, SplinePlan, SplineGradientResult,
                      SplineHessianResult, SplineAffineGradientResult, SplineAffineHessianResult)
from .fitting import BoundedFits, FitResult, BatchFitResult
from .likelihood import Likelihoods
from .discrete import configure_discrete
from .exponnorm import Exponnorm
from .sampling import Sampling
from .summary import Summaries
from .density import Densities
from .multivariate_sampling import MultivariateSampling
from .probability import Probabilities
from .multivariate_parameters import MultivariateParameters
from .distribution_batch import PoissonBinomialBatch, NormalInverseGammaBatch
from .score import Scores
from .optimize import ScalarSolvers, SolverResult
from .elementwise_solvers import ElementwiseSolvers, BatchSolverResult
from .aggregate_scores import AggregateScores
from .power_transform import PowerTransforms
from .random import RandomState
from .cluster import CLUSTER_GROUPS, Clustering, ClusterNode
from .spatial import Spatial
from .interpolate import (INTERPOLATE_GROUPS, Interpolation, RBFInterpolator,
                          NearestNDInterpolator, LinearNDInterpolator, CloughTocher2DInterpolator,
                          PPoly, BPoly, CubicInterpolator, BSpline, Interp1D, BarycentricInterpolator,
                          KroghInterpolator, FloaterHormannInterpolator, FitpackTCK, FitpackContinuation,
                          BivariateTCK, SphereSpline, AAA, RegularGridInterpolator)
from ._spatial_transforms import (
    SPATIAL_TRANSFORM_GROUPS, Rotation, RotationRNG, RotationSlerp, RigidTransform)
from ._spatial_extended import EXTENDED_TRANSFORM_GROUPS, RotationSpline, TransformArray
from ._spatial_geometry import GEOMETRY_GROUPS
from ._spatial_objects import OBJECT_GROUPS, ConvexHull, HalfspaceIntersection, SphericalVoronoi, KDTree
from .qmc import QMCEngine, QMCMultinomial, QMCNormal, PoissonDisk
from .kde import GaussianKDE
from .survival import logrank, LogrankResult
from .ecdf import ecdf, EmpiricalDistributionFunction, ECDFResult, ECDFConfidenceInterval
from .parabolic_sequences import ParabolicCylinderSequences
from .spheroidal_sequences import SpheroidalSequences
from .lambda_sequences import LambdaSequences
from .reductions import Reductions
from .descriptive import Descriptive
from .hypothesis import Hypothesis
from .resampling import Resampling
from .association import Association
from .contingency import Contingency
from .multiple_comparisons import MultipleComparisons, MultipleComparisonResult

from .binned import BinnedStatistics, BinnedStatisticResult
from .plots import ProbabilityPlots
from .integrate import Integration
from .ode import ODEResult, DenseSolution
from ._runtime import ArrayResult

from .sparse import SPARSE_GROUPS, Sparse, SparseMatrix
from .sparse_coo import COO_GROUPS, SparseND
from .sparse_storage import STORAGE_GROUPS, SparseMask, SparseCounts, EditableSparseMatrix, GridLaplacian
from .sparse_graph import GRAPH_GROUPS, Graphs, Graph, BipartiteGraph
from .sparse_solvers import (SOLVER_GROUPS, SparseSolvers, SparseFactor, SparseRecycle, SparseSolveResult,
                             SparseEigenResult, SparseSVDResult)
from .sparse_complex_solvers import COMPLEX_SOLVER_GROUPS, ComplexSparseFactor
from .sparse_complex_actions import ACTION_GROUPS, ComplexShiftCache, SparseActionResult
from .sparse_real_actions import REAL_ACTION_GROUPS, RealSparseActionResult, SparseNormEstimate


class Scifort(API):
    """Configured library interfaces with explicit, independent RNG streams."""
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        configure_discrete(self)
        self.fft = Transforms({name:getattr(self,name) for name in FFT_GROUPS})
        self.signal = Signal({name:getattr(self,name) for name in
            SIGNAL_GROUPS+SPECTRAL_GROUPS+MULTIDIM_SPECTRAL_GROUPS+INVERSE_STFT_GROUPS+
            STREAM_GROUPS+SHORT_TIME_FFT_GROUPS+CONVOLUTION_GROUPS+FILTERING_GROUPS+
            UTILITY_GROUPS+DESIGN_GROUPS+STATE_GROUPS+FREQUENCY_GROUPS+SIGNAL_TOOL_GROUPS+CZT_GROUPS+WAVELET_GROUPS+EXTREMA_DESIGN_GROUPS+SIGNAL_SPLINE_GROUPS+SPATIAL_FILTER_GROUPS})
        self.exponnorm = Exponnorm(self._library)
        self.ndimage = NDImage({name:getattr(self,name) for name in NDIMAGE_GROUPS})
        self.cluster = Clustering({name:getattr(self,name) for name in CLUSTER_GROUPS})
        self.interpolate = Interpolation({name:getattr(self,name) for name in INTERPOLATE_GROUPS})
        self.sparse = Sparse({name:getattr(self,name) for name in
                             SPARSE_GROUPS+COO_GROUPS+STORAGE_GROUPS+GRAPH_GROUPS+SOLVER_GROUPS+COMPLEX_SOLVER_GROUPS+ACTION_GROUPS+REAL_ACTION_GROUPS})
        self.spatial = Spatial(self.spatial_distance,
                               {name: getattr(self, name) for name in
                                SPATIAL_TRANSFORM_GROUPS+EXTENDED_TRANSFORM_GROUPS+GEOMETRY_GROUPS+OBJECT_GROUPS})
        self.censored = CensoredLikelihoods(self)
        self.fit = BoundedFits(self)
        self.likelihood = Likelihoods(self)
        self.sampling = Sampling(self)
        self.summary = Summaries(self)
        self.density = Densities(self)
        self.multivariate_sampling = MultivariateSampling(self)
        self.probability = Probabilities(self)
        self.multivariate_parameters = MultivariateParameters(self)
        self.poisson_binom_batch = PoissonBinomialBatch(self)
        self.normal_inverse_gamma_batch = NormalInverseGammaBatch(self)
        self.score = Scores(self)
        self.optimize = ScalarSolvers(self)
        self.power_transform = PowerTransforms(self._library)
        self.parabolic_cylinder_sequences = ParabolicCylinderSequences(self.parabolic_cylinder_values)
        self.spheroidal_sequences = SpheroidalSequences(self.spheroidal_values)
        self.lambda_sequences = LambdaSequences(self.bessel_misc_values)
        self.reductions = Reductions(self.real_reductions, self.complex_reductions)
        self.descriptive = Descriptive(self.descriptive_slices)
        self.hypothesis = Hypothesis(self.hypothesis_slices, self.hypothesis_cdf_callbacks)
        self.resampling = Resampling(self.resampling_slices, self.resampling_callbacks,
                                     self.resampling_simulation_callbacks, self.resampling_helpers)
        self.association = Association(self.association_slices)
        self.contingency = Contingency(self.contingency_slices)
        self.multiple_comparisons = MultipleComparisons(self.multiple_comparisons_slices)
        self.binned = BinnedStatistics(self.binned_statistics_slices)
        self.plots = ProbabilityPlots(self.plots, self.plot_callbacks)
        self.integrate = Integration(self.quadrature, self.adaptive_quadrature,
                                     self.multidimensional_integration, self.nested_integration,
                                     self.ode, self.complex_ode, self.bvp, self.complex_bvp)
        self.linalg = LinearAlgebra(self.linalg,self.svd_real,self.svd_complex,self.qr_real,self.qr_complex,
            self.qr_real_matrix,self.qr_complex_matrix,decompositions={
                name:getattr(self,name) for name in ('lu_real','lu_complex','eig_real','eig_complex',
                    'generalized_eig_rr','generalized_eig_rc','generalized_eig_cr','generalized_eig_cc',
                    'hermitian_real','hermitian_complex','dense_real','dense_complex',
                    'dense_real_matrix','dense_complex_matrix','det_inv_real','det_inv_complex',
                    'banded_real','banded_complex','banded_real_matrix','banded_complex_matrix',
                    'toeplitz_rr','toeplitz_rc','toeplitz_cr','toeplitz_cc',
                    'toeplitz_rr_matrix','toeplitz_rc_matrix','toeplitz_cr_matrix','toeplitz_cc_matrix',
                    'tridiagonal_eigen','banded_eigen_real','banded_eigen_complex',
                    'matrix_methods_real','matrix_methods_complex',
                    'matrix_methods_real_batch','matrix_methods_complex_batch',
                    'matrix_analysis_real','matrix_analysis_complex',
                    'matrix_trig_real','matrix_trig_complex',
                    'matrix_solvers_real','matrix_solvers_complex',
                    'schur_real','schur_real_complex','schur_complex',
                    'qz_rr','qz_rc','qz_cr','qz_cc','qz_real',
                    'ordqz_rr','ordqz_rc','ordqz_cr','ordqz_cc','ordqz_real',
                    'schur_factors_real','schur_factors_complex',
                    'balance_real','balance_complex','procrustes_rr','procrustes_rc','procrustes_cr','procrustes_cc',
                    'subspaces_real','subspaces_complex','subspace_angles_rr','subspace_angles_rc',
                    'subspace_angles_cr','subspace_angles_cc','funm_real_complex','funm_complex','funm_real')+
                    STRUCTURED_GROUPS+PRODUCT_GROUPS+FACTOR_EDIT_GROUPS+FACTOR_MAP_GROUPS+STRUCTURE_SOLVE_GROUPS+INTERPOLATIVE_GROUPS+MATRIXFREE_GROUPS})

    def rng(self, seed=12345):
        """Create a caller-owned native stream bound to this library instance."""
        return RandomState(self, seed)

    def qmc_engine_owner(self, method, d, state, **options):
        """Create a persistent QMC engine using an explicit caller-owned stream."""
        return QMCEngine(self, method, d, state, **options)

    def qmc_multinomial(self, pvals, n_trials, state, **options):
        """Create a persistent Sobol multinomial sampler with explicit RNG state."""
        return QMCMultinomial(self, pvals, n_trials, state, **options)

    def qmc_normal(self, mean, state, **options):
        """Create a persistent Sobol multivariate-normal sampler."""
        return QMCNormal(self, mean, state, **options)

    def poisson_disk(self, d, state, **options):
        """Create a persistent Poisson-disk sampler using caller-owned RNG state."""
        return PoissonDisk(self, d, state, **options)

    def logrank(self, x, y, *, x_right=None, y_right=None, alternative='two-sided'):
        """Compare ordinary/right-censored survival samples with explicit alternatives."""
        return logrank(self, x, y, x_right=x_right, y_right=y_right, alternative=alternative)

    def ecdf(self, sample, *, right=None):
        """Create independent empirical CDF/SF owners; optionally include right censoring."""
        return ecdf(self, sample, right=right)

    def gaussian_kde(self, dataset, bw_method=None, weights=None):
        """Create an owning KDE; use close() or a context manager to release it."""
        return GaussianKDE(self, dataset, bw_method=bw_method, weights=weights)


__all__ = ['Scifort', 'CensoredLikelihoods', 'BoundedFits', 'FitResult', 'BatchFitResult', 'Likelihoods',
           'Sampling', 'Summaries', 'Densities', 'MultivariateSampling', 'Probabilities', 'MultivariateParameters',
           'PoissonBinomialBatch', 'NormalInverseGammaBatch',
           'Scores', 'AggregateScores', 'PowerTransforms', 'BinnedStatisticResult', 'ArrayResult', 'MultipleComparisonResult',
           'PolePlacementResult', 'WhittakerResult', 'CZTPlan', 'ZoomFFTPlan', 'RandomState', 'GaussianKDE', 'QMCEngine',
           'QMCMultinomial', 'QMCNormal', 'PoissonDisk',
           'EmpiricalDistributionFunction', 'ECDFResult', 'ECDFConfidenceInterval', 'LogrankResult',
           'ODEResult', 'DenseSolution', 'SplinePlan', 'SplineGradientResult', 'SplineHessianResult',
           'SplineAffineGradientResult', 'SplineAffineHessianResult', 'ClusterNode',
           'Rotation', 'RotationRNG', 'RotationSlerp', 'RigidTransform',
           'RotationSpline', 'TransformArray', 'ConvexHull', 'HalfspaceIntersection',
           'SphericalVoronoi', 'KDTree', 'RBFInterpolator', 'NearestNDInterpolator',
           'LinearNDInterpolator', 'CloughTocher2DInterpolator', 'PPoly', 'BPoly', 'CubicInterpolator',
           'BSpline', 'Interp1D', 'BarycentricInterpolator', 'KroghInterpolator', 'FloaterHormannInterpolator',
           'FitpackTCK', 'FitpackContinuation', 'BivariateTCK', 'SphereSpline', 'AAA',
           'RegularGridInterpolator', 'SparseMatrix', 'SparseND', 'SparseMask', 'SparseCounts',
           'EditableSparseMatrix', 'GridLaplacian', 'Graphs', 'Graph', 'BipartiteGraph',
           'SparseSolvers', 'SparseFactor', 'SparseRecycle', 'SparseSolveResult',
           'SparseEigenResult', 'SparseSVDResult', 'ComplexSparseFactor', 'ComplexShiftCache',
           'SparseActionResult', 'RealSparseActionResult', 'SparseNormEstimate',
           'ScalarSolvers', 'SolverResult', 'ElementwiseSolvers', 'BatchSolverResult']
