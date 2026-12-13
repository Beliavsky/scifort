# SPDX-License-Identifier: MIT
"""NumPy conventions for native spatial operations; calculations stay in Fortran."""
from math import isqrt
import numpy as np

DISTANCE_METRICS = (
    'euclidean', 'sqeuclidean', 'cityblock', 'chebyshev', 'minkowski',
    'cosine', 'correlation', 'hamming', 'jaccard', 'canberra', 'braycurtis',
    'dice', 'rogerstanimoto', 'russellrao', 'sokalsneath', 'yule',
    'jensenshannon', 'seuclidean', 'mahalanobis',
)


def _real(value, name, rank):
    if np.iscomplexobj(value):
        raise TypeError(name + ' must be real')
    result = np.asarray(value, dtype=np.float64)
    if result.ndim != rank:
        raise ValueError(name + ' must have rank ' + str(rank))
    return result


def _finish(result, name):
    if result.status:
        raise ValueError(name + ' failed with native/transport status ' + str(result.status))
    return result.outputs['values']


class Distances:
    """19 native metrics, batch distances and condensed/square conversions.

    Observations occupy rows. ``V`` and ``VI`` follow SciPy names for component
    variance and inverse covariance. None preserves native optional absence.
    Parameters and endpoint limitations follow the native distance contract.
    """
    def __init__(self, raw):
        self._raw = raw

    def _options(self, metric, p, w, V, VI, base):
        if metric is not None and metric not in DISTANCE_METRICS:
            raise ValueError('unsupported metric: ' + str(metric))
        return dict(metric=metric, p=p, w=None if w is None else _real(w, 'w', 1),
                    variance=None if V is None else _real(V, 'V', 1),
                    inv_cov=None if VI is None else _real(VI, 'VI', 2), base=base)

    def point_distance(self, u, v, metric=None, *, p=None, w=None, V=None, VI=None, base=None):
        """Evaluate one distance; default metric is Euclidean."""
        u = _real(u, 'u', 1)
        v = _real(v, 'v', 1)
        return float(_finish(self._raw.point_distance(
            u, v, **self._options(metric, p, w, V, VI, base)), 'point_distance'))

    def pdist(self, X, metric=None, *, p=None, w=None, V=None, VI=None, base=None):
        """Condensed upper triangle in lexicographic row-pair order."""
        X = _real(X, 'X', 2)
        n = len(X)
        values = _finish(self._raw.pdist(
            X, n_values1=n*(n-1)//2, **self._options(metric, p, w, V, VI, base)), 'pdist')
        return values

    def cdist(self, XA, XB, metric=None, *, p=None, w=None, V=None, VI=None, base=None):
        """All pairwise distances, returned as (len(XA), len(XB))."""
        XA = _real(XA, 'XA', 2)
        XB = _real(XB, 'XB', 2)
        return _finish(self._raw.cdist(
            XA, XB, n_values1=len(XA), n_values2=len(XB),
            **self._options(metric, p, w, V, VI, base)), 'cdist')

    def squareform(self, X, force='no', checks=True):
        """Convert a condensed vector and square matrix; empty vector gives (1,1)."""
        if np.iscomplexobj(X):
            raise TypeError('X must be real')
        X = np.asarray(X, dtype=np.float64)
        if force not in ('no', 'tomatrix', 'tovector'):
            raise ValueError('force must be no, tomatrix or tovector')
        if not isinstance(checks, (bool, np.bool_)):
            raise TypeError('checks must be boolean')
        if X.ndim == 1 and force != 'tovector':
            m = len(X)
            n = (1 + isqrt(1 + 8*m))//2
            if n*(n-1)//2 != m:
                raise ValueError('condensed length must be triangular')
            return _finish(self._raw.squareform_to_matrix(
                X, n_values1=n, n_values2=n), 'squareform')
        if X.ndim == 2 and force != 'tomatrix':
            n = len(X)
            return _finish(self._raw.squareform_to_vector(
                X, checks=bool(checks), n_values1=n*(n-1)//2), 'squareform')
        raise ValueError('X rank is incompatible with force')

    def __getattr__(self, name):
        if name not in DISTANCE_METRICS:
            raise AttributeError(name)
        def metric(u, v, **options):
            return self.point_distance(u, v, name, **options)
        metric.__name__ = name
        metric.__doc__ = 'Evaluate the native ' + name + ' distance between two vectors.'
        return metric

    def __dir__(self):
        return sorted(set(super().__dir__()) | set(DISTANCE_METRICS))


class Spatial:
    """Spatial interfaces; numerical work is performed by native procedures."""
    def __init__(self, distance, transforms=None):
        self.distance = Distances(distance)
        from ._spatial_geometry import Geometry
        self._geometry = Geometry(transforms or {})
        from ._spatial_objects import SpatialObjects
        self._objects = SpatialObjects(transforms or {})
        if transforms is not None:
            from ._spatial_transforms import SpatialTransforms
            self.transform = SpatialTransforms(transforms)

    def directed_hausdorff(self, u, v, *, early_break=None):
        return self._geometry.directed_hausdorff(u, v, early_break=early_break)

    def hausdorff_distance(self, u, v):
        """SciFort extension: symmetric distance with witnesses and direction."""
        return self._geometry.hausdorff_distance(u, v)

    def procrustes(self, data1, data2):
        return self._geometry.procrustes(data1, data2)

    def orthogonal_procrustes(self, a, b):
        return self._geometry.orthogonal_procrustes(a, b)

    def geometric_slerp(self, start, finish, t, *, tol=None):
        return self._geometry.geometric_slerp(start, finish, t, tol=tol)

    def convex_hull(self, points):
        return self._objects.convex_hull(points)

    def halfspace_intersection(self, halfspaces, interior_point):
        return self._objects.halfspace_intersection(halfspaces, interior_point)

    def spherical_voronoi(self, points, *, radius=None, center=None, threshold=None):
        return self._objects.spherical_voronoi(points, radius=radius, center=center, threshold=threshold)

    def kd_tree(self, points, *, boxsize=None):
        return self._objects.kd_tree(points, boxsize=boxsize)

    ConvexHull = convex_hull
    HalfspaceIntersection = halfspace_intersection
    SphericalVoronoi = spherical_voronoi
    KDTree = kd_tree
