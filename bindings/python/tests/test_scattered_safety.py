# SPDX-License-Identifier: MIT
"""Force private capacity/depth guards without changing their numerical bodies."""
import shutil
import tempfile
from pathlib import Path
import unittest
import test_quadrature_c_api as fixture


class ScatteredSafetyTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which('gfortran'),'gfortran required')
    def test_exhausted_faces_and_deep_bvh_return_without_aborting(self):
        root=fixture.ROOT
        original=(root/'src/interpolate_scattered.f90').read_text()
        declarations=('    public :: scattered_core, nd_toggle_face, add_cavity_face, &\n'
                      '        find_containing_simplex, find_containing_tetra\n')
        marker='    public :: delaunay_2d, delaunay_3d, delaunay_nd\n'
        projected=original.replace(marker,marker+declarations,1)
        self.assertEqual(projected.replace(declarations,'',1),original)
        # Only accessibility is changed in this temporary test copy. The production
        # procedures, types, constants and license notice remain byte-for-byte intact.
        with tempfile.TemporaryDirectory(prefix='scifort-scattered-safety-') as directory:
            folder=Path(directory);source=folder/'scattered.f90'
            source.write_text(projected,encoding='ascii')
            driver=folder/'probe.f90';driver.write_text(PROBE,encoding='ascii')
            for label,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv','-fbacktrace']),('optimized',['-O3'])):
                with self.subTest(profile=label):
                    build=folder/label;build.mkdir()
                    executable=build/'probe.exe'
                    fixture.run(['gfortran',*flags,'-std=f2018','-fimplicit-none',
                        '-Werror=implicit-interface','-J',build,'-I',build,
                        root/'src/kinds.f90',root/'src/interpolate_kdtree.f90',source,driver,
                        '-o',executable],cwd=build)
                    output=fixture.run([executable],cwd=build)
                    self.assertIn('four scattered safety guards PASS',output)


PROBE='''! SPDX-License-Identifier: MIT
program probe
    use scifort_kinds, only: dp
    use scifort_interpolate_scattered, only: scattered_core, nd_toggle_face, &
        add_cavity_face, find_containing_simplex, find_containing_tetra
    implicit none
    integer, parameter :: depth=130, nodes=2*depth+1
    type(scattered_core) :: simple, tetra
    integer, allocatable :: faces(:,:)
    integer :: count, i, best, visited
    real(dp) :: w(3), wt(4)

    allocate(faces(2,0))
    count=0
    call nd_toggle_face(faces,count,[1,2])
    if (count/=-1) error stop 'ND capacity failure was not reported'
    call nd_toggle_face(faces,count,[2,3])
    if (count/=-1) error stop 'ND failure was not sticky'
    deallocate(faces)
    allocate(faces(2,1))
    faces(:,1)=[1,2]
    count=1
    call nd_toggle_face(faces,count,[2,1])
    if (count/=1 .or. any(faces/=0)) error stop 'ND cancellation at full capacity'
    deallocate(faces)
    allocate(faces(3,0))
    count=0
    call add_cavity_face(faces,count,[1,2,3])
    if (count/=-1) error stop '3D capacity failure was not reported'
    call add_cavity_face(faces,count,[2,3,4])
    if (count/=-1) error stop '3D failure was not sticky'
    deallocate(faces)
    allocate(faces(3,1))
    faces(:,1)=[1,2,3]
    count=1
    call add_cavity_face(faces,count,[3,2,1])
    if (count/=1 .or. any(faces/=0)) error stop '3D cancellation at full capacity'

    allocate(simple%points(3,2),simple%external_simplices(3,1), &
        simple%simplex_inverse_valid(1),simple%simplex_min(2,1),simple%simplex_max(2,1))
    simple%points=reshape([0._dp,1._dp,0._dp,0._dp,0._dp,1._dp],[3,2])
    simple%external_simplices(:,1)=[1,2,3]
    simple%simplex_inverse_valid=.false.
    simple%simplex_min=0._dp
    simple%simplex_max=1._dp
    simple%simplex_index%node_count=nodes
    allocate(simple%simplex_index%order(1),simple%simplex_index%child_l(nodes), &
        simple%simplex_index%child_r(nodes),simple%simplex_index%first(nodes), &
        simple%simplex_index%last(nodes),simple%simplex_index%bbox_min(2,nodes), &
        simple%simplex_index%bbox_max(2,nodes),simple%simplex_index%margin(2))
    simple%simplex_index%order=1
    simple%simplex_index%child_l=0
    simple%simplex_index%child_r=0
    simple%simplex_index%first=1
    simple%simplex_index%last=1
    simple%simplex_index%bbox_min=0._dp
    simple%simplex_index%bbox_max=1._dp
    simple%simplex_index%margin=0._dp
    do i=1,depth
        simple%simplex_index%child_l(i)=i+1
        simple%simplex_index%child_r(i)=depth+1+i
    end do
    call find_containing_simplex(simple,[.25_dp,.25_dp],best,w,visited)
    if (best/=1 .or. visited/=1) error stop 'deep simplex lookup failed'
    if (maxval(abs(w-[.5_dp,.25_dp,.25_dp]))>1.e-14_dp) error stop 'deep simplex weights'

    allocate(tetra%points(4,3),tetra%tetrahedra(4,1))
    tetra%points=0._dp
    tetra%points(2,1)=1._dp
    tetra%points(3,2)=1._dp
    tetra%points(4,3)=1._dp
    tetra%tetrahedra(:,1)=[1,2,3,4]
    tetra%tetra_index%node_count=nodes
    allocate(tetra%tetra_index%order(1),tetra%tetra_index%child_l(nodes), &
        tetra%tetra_index%child_r(nodes),tetra%tetra_index%first(nodes), &
        tetra%tetra_index%last(nodes),tetra%tetra_index%bbox_min(3,nodes), &
        tetra%tetra_index%bbox_max(3,nodes),tetra%tetra_index%tetra_min(3,1), &
        tetra%tetra_index%tetra_max(3,1))
    tetra%tetra_index%order=1
    tetra%tetra_index%child_l=0
    tetra%tetra_index%child_r=0
    tetra%tetra_index%first=1
    tetra%tetra_index%last=1
    tetra%tetra_index%bbox_min=0._dp
    tetra%tetra_index%bbox_max=1._dp
    tetra%tetra_index%tetra_min=0._dp
    tetra%tetra_index%tetra_max=1._dp
    do i=1,depth
        tetra%tetra_index%child_l(i)=i+1
        tetra%tetra_index%child_r(i)=depth+1+i
    end do
    call find_containing_tetra(tetra,[.1_dp,.2_dp,.3_dp],best,wt,visited)
    if (best/=1 .or. visited/=1) error stop 'deep tetra lookup failed'
    if (maxval(abs(wt-[.4_dp,.1_dp,.2_dp,.3_dp]))>1.e-14_dp) error stop 'deep tetra weights'
    print '(a)', 'four scattered safety guards PASS'
end program probe
'''
