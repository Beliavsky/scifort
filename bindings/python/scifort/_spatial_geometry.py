# SPDX-License-Identifier: MIT
"""Python conventions over generated symmetry and geometry interfaces."""
from contextlib import ExitStack
import numpy as np
from ._spatial_transforms import _finish, _real, Rotation

GEOMETRY_GROUPS = ('spatial_symmetry', 'spatial_hausdorff', 'spatial_procrustes', 'spatial_slerp')


def _required(raw):
    if raw is None:
        raise RuntimeError('the requested geometry interfaces were not supplied')
    return raw


def _pair(first, second, rank):
    """Give the strict raw ABI disjoint storage even for repeated Python inputs."""
    first, second = _real(first, rank), _real(second, rank)
    if np.shares_memory(first, second):
        second = second.copy()
    return first, second


def create_group(interface, group, axis=None):
    raw = _required(interface._symmetry)
    return interface._new(False, 'create_group', group, axis=axis, raw=raw)


def reduce_rotation(value, left=None, right=None, return_indices=False):
    interface = value._interface
    raw = _required(interface._symmetry)
    interface._accept(value)
    for group in (left, right):
        if group is not None:
            interface._accept(group)
            if group.single:
                raise TypeError('symmetry groups must be rotation stacks')
    with ExitStack() as context:
        # Concatenation copies private stack values without converting them.
        seen = {value._handle._pointer.value}
        groups = []
        for group in (left, right):
            if group is not None:
                if group._handle._pointer.value in seen:
                    group = context.enter_context(interface.rotation.concatenate([group]))
                seen.add(group._handle._pointer.value)
            groups.append(group)
        actual_left, actual_right = groups
        suffix = ('both' if left is not None and right is not None else
                  'left' if left is not None else 'right' if right is not None else 'none')
        name = 'reduce_'+('rotation' if value.single else 'stack')+'_'+suffix
        options = {}
        if actual_left is not None:
            options['left'] = actual_left._handle
        if actual_right is not None:
            options['right'] = actual_right._handle
        if return_indices:
            name += '_indices'
            if not value.single:
                options.update(n_index_left1=len(value), n_index_right1=len(value))
        owner = interface._owner
        handle = _finish((owner.rotation_create if value.single else owner.rotation_stack_create)())['handle']
        try:
            result = _finish(getattr(raw, name)(value._handle, destination=handle, **options))
            reduced = Rotation(interface, handle, value.single)
            if not return_indices:
                return reduced
            indices = []
            for group, arg in ((left, 'index_left'), (right, 'index_right')):
                native = result[arg]
                indices.append(None if group is None else
                               int(native)-1 if value.single else np.asarray(native)-1)
            return reduced, *indices
        except Exception:
            handle.close()
            raise


class Geometry:
    """Row-oriented point geometry; numerical calculations stay native."""
    def __init__(self, groups):
        self._hausdorff = groups.get('spatial_hausdorff')
        self._procrustes = groups.get('spatial_procrustes')
        self._slerp = groups.get('spatial_slerp')

    def directed_hausdorff(self, u, v, *, early_break=None):
        """Return distance and zero-based witnesses; ties follow native input order."""
        u, v = _pair(u, v, 2)
        out = _finish(_required(self._hausdorff).directed_hausdorff(
            u, v, early_break=early_break))
        return float(out['value']), int(out['index_u'])-1, int(out['index_v'])-1

    def hausdorff_distance(self, u, v):
        """SciFort extension: symmetric distance, witnesses and u-to-v flag."""
        u, v = _pair(u, v, 2)
        out = _finish(_required(self._hausdorff).hausdorff_distance(u, v))
        return (float(out['value']), int(out['index_u'])-1, int(out['index_v'])-1,
                bool(out['from_u']))

    def orthogonal_procrustes(self, a, b):
        """Return the real orthogonal map R minimizing ||a R-b|| and its scale."""
        a, b = _pair(a, b, 2)
        d = a.shape[1]
        out = _finish(_required(self._procrustes).orthogonal_procrustes(
            a, b, n_rotation1=d, n_rotation2=d))
        return out['rotation'], float(out['scale'])

    def procrustes(self, data1, data2):
        """Return standardized reference, fitted configuration and disparity."""
        data1, data2 = _pair(data1, data2, 2)
        n, d = data1.shape
        out = _finish(_required(self._procrustes).procrustes(data1, data2,
            n_mtx11=n, n_mtx12=d, n_mtx21=n, n_mtx22=d))
        return out['mtx1'], out['mtx2'], float(out['disparity'])

    def geometric_slerp(self, start, finish, t, *, tol=None):
        """A unique unit-sphere arc; finite extrapolation is a SciFort extension."""
        start, finish = _pair(start, finish, 1)
        t = _real(t)
        if np.shares_memory(t, start) or np.shares_memory(t, finish):
            t = t.copy()
        raw = _required(self._slerp)
        if t.ndim==0:
            out = _finish(raw.geometric_slerp_scalar(start, finish, float(t), tol=tol,
                                                    n_value1=len(start)))
        elif t.ndim==1:
            out = _finish(raw.geometric_slerp_array(start, finish, t, tol=tol,
                                                   n_value1=len(t), n_value2=len(start)))
        else:
            raise ValueError('path fractions must be scalar or a vector')
        return out['value']
