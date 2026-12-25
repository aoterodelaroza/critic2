! Copyright (c) 2007-2022 Alberto Otero de la Roza <aoterodelaroza@gmail.com>,
! Ángel Martín Pendás <angel@fluor.quimica.uniovi.es> and Víctor Luaña
! <victor@fluor.quimica.uniovi.es>.
!
! critic2 is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or (at
! your option) any later version.
!
! critic2 is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.

! Toolbox with miscellaneous tools.
submodule (tools) proc
  implicit none

contains

  !xx! uniqing
  !> Returns all diferent vectors v(i,3) (i = 1, n) existing in the
  !> initial set v(k,3) (k=1, n, cartesian coordinates). Only
  !> v(nini,3) through v(nfin,3) are sorted. In the output, nfin
  !> returns the index for the last element. The comparison is
  !> performed in cartesian coordinates.
  module subroutine uniqc(v, nini, nfin, eps)
    integer, intent(in) :: nini !< Starting index
    integer, intent(inout) :: nfin !< End index
    real*8, intent(inout), dimension(3,*) :: v !< The initial and final array
    real*8, intent(in) :: eps

    real*8 :: eps2, x(3), dist2
    integer :: i, j, nfin0
    logical :: found(nini:nfin)

    if (nfin < nini) return

    eps2 = eps * eps

    found = .false.
    !$omp parallel do private(x,dist2)
    do i = nini, nfin
       !$omp flush(found)
       if (found(i)) cycle
       do j = i+1, nfin
          !$omp flush(found)
          if (found(j)) cycle
          x = abs(v(:,i) - v(:,j))
          if (any(x > eps)) cycle
          dist2 = x(1)*x(1) + x(2)*x(2) + x(3)*x(3)
          if (dist2 < eps2) then
             !$omp critical (write)
             found(j) = .true.
             !$omp end critical (write)
             exit
          end if
       end do
    end do
    !$omp end parallel do

    ! rearrange
    nfin0 = nini-1
    do i = nini, nfin
       if (.not.found(i)) then
          nfin0 = nfin0 + 1
          v(:,nfin0) = v(:,i)
       end if
    end do
    nfin = nfin0

  end subroutine uniqc

  !xx! sorting
  !> Sort the elements of the array arr in ascending order using the
  !> quicksort algorithm (real*8 version). iord is the initial order
  !> of data in arr and first and last the intervals for elements to
  !> be analyzed. In the output, iord contains the final order in the
  !> array arr. This sort is not stable.
  module subroutine qcksort_r8(arr, iord, first, last)
    !.....The stack starts with nstack elements (~2log2(last-first+1) are
    !     enough) and grows if it runs out.
    real*8, dimension(:), intent(in) :: arr !< Array to be sorted
    integer, dimension(:), intent(inout) :: iord !< Permutation array
    integer, intent(in) :: first !< First index
    integer, intent(in) :: last  !< Last index

    integer           m, nstack
    parameter         (m=7, nstack=50)
    real*8            fm, fa, fc, fmi
    parameter         (fm=7875d0, fa=211d0, fc=1663d0, fmi=1.2698413d-4)
    integer           jstack, l, ir, j, na, i, iq
    integer, allocatable :: istack(:), iaux(:)
    real*8            fx, a

    allocate(istack(nstack))
    jstack=0
    l=first
    ir=last
    fx=0d0
10  if(ir-l.lt.m)then
       do j=l+1,ir
          na=iord(j)
          a=arr(na)
          do i=j-1,first,-1
             if(arr(iord(i)).le.a) go to 12
             iord(i+1)=iord(i)
          enddo
          i=first-1
12        iord(i+1)=na
       enddo
       if(jstack.eq.0) then
          return
       end if
       ir=istack(jstack)
       l=istack(jstack-1)
       jstack=jstack-2
    else
       i=l
       j=ir
       fx=mod(fx*fa+fc,fm)
       iq=l+int((ir-l+1)*(fx*fmi))
       na=iord(iq)
       a=arr(na)
       iord(iq)=iord(l)
20     continue
21     if (j.ge.first) then
          if (a.lt.arr(iord(j))) then
             j=j-1
             goto 21
          endif
       endif
       if(j.le.i)then
          iord(i)=na
          go to 30
       endif
       iord(i)=iord(j)
       i=i+1
22     if (i.le.last) then
          if (a.gt.arr(iord(i))) then
             i=i+1
             goto 22
          endif
       endif
       if(j.le.i)then
          iord(j)=na
          i=j
          go to 30
       endif
       iord(j)=iord(i)
       j=j-1
       go to 20
30     jstack=jstack+2
       if(jstack.gt.size(istack)) then
          allocate(iaux(2*size(istack)))
          iaux(1:size(istack)) = istack
          call move_alloc(iaux,istack)
       end if
       if(ir-i.ge.i-l)then
          istack(jstack)=ir
          istack(jstack-1)=i+1
          ir=i-1
       else
          istack(jstack)=i-1
          istack(jstack-1)=l
          l=i+1
       endif
    endif
    go to 10
  end subroutine qcksort_r8

  !> Sort the elements of the array arr in ascending order using the
  !> quicksort algorithm (integer*4 version). iord is the initial
  !> order of data in arr and first and last the intervals for
  !> elements to be analyzed. In the output, iord contains the final
  !> order in the array arr. This sort is not stable.
  module subroutine qcksort_i4(iarr, iord, first, last)
    integer, dimension(:), intent(in) :: iarr !< Array to be sorted
    integer, dimension(:), intent(inout) :: iord !< Permutation array
    integer, intent(in) :: first !< First index
    integer, intent(in) :: last  !< Last index

    integer, parameter :: m=7, nstack=100
    real*8, parameter :: fm=7875.d0, fa=211.d0, fc=1663.d0, fmi=1.2698413d-4
    integer, allocatable :: istack(:), iaux(:)
    integer :: jstack, l, ir, j, na, a, i, iq
    real*8 :: fx

    allocate(istack(nstack))
    jstack=0
    l=first
    ir=last
    fx=0
10  if(ir-l.lt.m)then
       do j=l+1,ir
          na=iord(j)
          a=iarr(na)
          do i=j-1,first,-1
             if(iarr(iord(i)).le.a) go to 12
             iord(i+1)=iord(i)
          enddo
          i=first-1
12        iord(i+1)=na
       enddo
       if(jstack.eq.0)return
       ir=istack(jstack)
       l=istack(jstack-1)
       jstack=jstack-2
    else
       i=l
       j=ir
       fx=mod(fx*fa+fc,fm)
       iq=l+int((ir-l+1)*(fx*fmi))
       na=iord(iq)
       a=iarr(na)
       iord(iq)=iord(l)
20     continue
21     if (j.ge.first) then
          if (a.lt.iarr(iord(j))) then
             j=j-1
             goto 21
          endif
       endif
       if(j.le.i)then
          iord(i)=na
          go to 30
       endif
       iord(i)=iord(j)
       i=i+1
22     if (i.le.last) then
          if (a.gt.iarr(iord(i))) then
             i=i+1
             goto 22
          endif
       endif
       if(j.le.i)then
          iord(j)=na
          i=j
          go to 30
       endif
       iord(j)=iord(i)
       j=j-1
       go to 20
30     jstack=jstack+2
       if(jstack.gt.size(istack)) then
          allocate(iaux(2*size(istack)))
          iaux(1:size(istack)) = istack
          call move_alloc(iaux,istack)
       end if
       if(ir-i.ge.i-l)then
          istack(jstack)=ir
          istack(jstack-1)=i+1
          ir=i-1
       else
          istack(jstack)=i-1
          istack(jstack-1)=l
          l=i+1
       endif
    endif
    go to 10
  end subroutine qcksort_i4

  !> Apply quicksort in-place, real*8 version
  module subroutine qcksort_r8_inplace(arr)
    real*8, intent(inout) :: arr(:)

    integer :: i, n
    integer, allocatable :: iord(:)

    n = size(arr,1)
    allocate(iord(n))
    do i = 1, n
       iord(i) = i
    end do
    call qcksort_r8(arr,iord,1,n)
    arr = arr(iord)
    deallocate(iord)

  end subroutine qcksort_r8_inplace

  !> Apply quicksort in-place, integer*4 version
  module subroutine qcksort_i4_inplace(arr)
    integer, intent(inout) :: arr(:)

    integer :: i, n
    integer, allocatable :: iord(:)

    n = size(arr,1)
    allocate(iord(n))
    do i = 1, n
       iord(i) = i
    end do
    call qcksort_i4(arr,iord,1,n)
    arr = arr(iord)
    deallocate(iord)

  end subroutine qcksort_i4_inplace

  !> Sort a real*8 array (arr(ini:n)) in ascending order by
  !> mergesort. Returns the ordering permutation in array iord
  !> (normally, iord = ini:n). This sort is stable and uses n
  !> additional work space.
  pure module subroutine mergesort_r8(arr,iord,ini,n)
    real*8, dimension(:), intent(in) :: arr
    integer, dimension(:), intent(inout) :: iord
    integer, intent(in) :: ini, n

    integer :: w, i
    integer :: ileft, iright, iend
    integer :: i0, i1, k
    integer, allocatable :: iaux(:)
    logical :: doleft, useaux

    if (n <= ini) return
    w = 1
    allocate(iaux(ini:n))

    useaux = .false.
    do while (w < n)
       useaux = .not.useaux
       do i = ini, n, 2*w
          ileft = i
          iright = min(i+w,n)
          iend = min(i+2*w,n+1)

          i0 = ileft
          i1 = iright
          do k = ileft, iend-1
             doleft = (i1 >= iend)
             if (useaux) then
                if (.not.doleft) doleft = (arr(iord(i0)) <= arr(iord(i1)))
                if (i0 < iright .and. doleft) then
                   iaux(k) = iord(i0)
                   i0 = i0 + 1
                else
                   iaux(k) = iord(i1)
                   i1 = i1 + 1
                end if
             else
                if (.not.doleft) doleft = (arr(iaux(i0)) <= arr(iaux(i1)))
                if (i0 < iright .and. doleft) then
                   iord(k) = iaux(i0)
                   i0 = i0 + 1
                else
                   iord(k) = iaux(i1)
                   i1 = i1 + 1
                end if
             end if
          end do
       end do
       w = 2 * w
    end do
    if (useaux) iord(ini:n) = iaux
    deallocate(iaux)

  end subroutine mergesort_r8

  !> Sort an integer*4 array (arr(ini:n)) in ascending order by
  !> mergesort. Returns the ordering permutation in array iord
  !> (normally, iord = ini:n). This sort is stable and uses n
  !> additional work space.
  pure module subroutine mergesort_i4(arr, iord, ini, n)
    integer, dimension(:), intent(in) :: arr
    integer, dimension(:), intent(inout) :: iord
    integer, intent(in) :: ini, n

    integer :: w, i
    integer :: ileft, iright, iend
    integer :: i0, i1, k
    integer, allocatable :: iaux(:)
    logical :: doleft, useaux

    if (n <= ini) return
    w = 1
    allocate(iaux(ini:n))

    useaux = .false.
    do while (w < n)
       useaux = .not.useaux
       do i = ini, n, 2*w
          ileft = i
          iright = min(i+w,n)
          iend = min(i+2*w,n+1)

          i0 = ileft
          i1 = iright
          do k = ileft, iend-1
             doleft = (i1 >= iend)
             if (useaux) then
                if (.not.doleft) doleft = (arr(iord(i0)) <= arr(iord(i1)))
                if (i0 < iright .and. doleft) then
                   iaux(k) = iord(i0)
                   i0 = i0 + 1
                else
                   iaux(k) = iord(i1)
                   i1 = i1 + 1
                end if
             else
                if (.not.doleft) doleft = (arr(iaux(i0)) <= arr(iaux(i1)))
                if (i0 < iright .and. doleft) then
                   iord(k) = iaux(i0)
                   i0 = i0 + 1
                else
                   iord(k) = iaux(i1)
                   i1 = i1 + 1
                end if
             end if
          end do
       end do
       w = 2 * w
    end do
    if (useaux) iord(ini:n) = iaux
    deallocate(iaux)

  end subroutine mergesort_i4

  !> Sort a variable-length string array (arr(ini:n)) in ascending
  !> order by mergesort. Returns the ordering permutation in array
  !> iord (normally, iord = ini:n). This sort is stable and uses n
  !> additional work space.
  pure module subroutine mergesort_str(arr, iord, ini, n)
    type(vstring), dimension(:), intent(in) :: arr
    integer, dimension(:), intent(inout) :: iord
    integer, intent(in) :: ini, n

    integer :: w, i
    integer :: ileft, iright, iend
    integer :: i0, i1, k
    integer, allocatable :: iaux(:)
    logical :: doleft, useaux

    if (n <= ini) return
    w = 1
    allocate(iaux(ini:n))

    useaux = .false.
    do while (w < n)
       useaux = .not.useaux
       do i = ini, n, 2*w
          ileft = i
          iright = min(i+w,n)
          iend = min(i+2*w,n+1)

          i0 = ileft
          i1 = iright
          do k = ileft, iend-1
             doleft = (i1 >= iend)
             if (useaux) then
                if (.not.doleft) doleft = (arr(iord(i0))%s <= arr(iord(i1))%s)
                if (i0 < iright .and. doleft) then
                   iaux(k) = iord(i0)
                   i0 = i0 + 1
                else
                   iaux(k) = iord(i1)
                   i1 = i1 + 1
                end if
             else
                if (.not.doleft) doleft = (arr(iaux(i0))%s <= arr(iaux(i1))%s)
                if (i0 < iright .and. doleft) then
                   iord(k) = iaux(i0)
                   i0 = i0 + 1
                else
                   iord(k) = iaux(i1)
                   i1 = i1 + 1
                end if
             end if
          end do
       end do
       w = 2 * w
    end do
    if (useaux) iord(ini:n) = iaux
    deallocate(iaux)

  end subroutine mergesort_str

  !> Return the atom type for TINKER's tiny force field (see tiny.prm
  !> in the TINKER distribution). iz is the atomic number and nn is
  !> the number of neighbors. Return 0 if the atom is unknown.
  pure module function tiny_atom_type(iz,nn)
    integer, intent(in) :: iz, nn
    integer :: tiny_atom_type

    if (iz == 1 .and. nn == 0) then
       tiny_atom_type = 10 ! atom 10 H "H Atom" 1 1.000 0
    elseif (iz == 1 .and. nn == 1) then
       tiny_atom_type = 11 ! atom 11 H "H Monovalent" 1 1.000 1
    elseif (iz == 1 .and. nn == 2) then
       tiny_atom_type = 12 ! atom 12 H "H Divalent" 1 1.000 2
    elseif (iz == 2 .and. nn == 0) then
       tiny_atom_type = 20 ! atom 20 He "He Atom" 2 4.000 0
    elseif (iz == 5 .and. nn == 3) then
       tiny_atom_type = 53 ! atom 53 B "B Trivalent" 5 10.800 3
    elseif (iz == 5 .and. nn == 4) then
       tiny_atom_type = 54 ! atom 54 B "B Tetravalent" 5 10.800 4
    elseif (iz == 6 .and. nn == 2) then
       tiny_atom_type = 62 ! atom 62 C "C Divalent" 6 12.000 2
    elseif (iz == 6 .and. nn == 3) then
       tiny_atom_type = 63 ! atom 63 C "C Trivalent" 6 12.000 3
    elseif (iz == 6 .and. nn == 4) then
       tiny_atom_type = 64 ! atom 64 C "C Tetravalent" 6 12.000 4
    elseif (iz == 7 .and. nn == 1) then
       tiny_atom_type = 71 ! atom 71 N "N Monovalent" 7 14.000 1
    elseif (iz == 7 .and. nn == 2) then
       tiny_atom_type = 72 ! atom 72 N "N Divalent" 7 14.000 2
    elseif (iz == 7 .and. nn == 3) then
       tiny_atom_type = 73 ! atom 73 N "N Trivalent" 7 14.000 3
    elseif (iz == 7 .and. nn == 4) then
       tiny_atom_type = 74 ! atom 74 N "N+ Tetravalent" 7 14.000 4
    elseif (iz == 8 .and. nn == 1) then
       tiny_atom_type = 81 ! atom 81 O "O Monovalent" 8 16.000 1
    elseif (iz == 8 .and. nn == 2) then
       tiny_atom_type = 82 ! atom 82 O "O Divalent" 8 16.000 2
    elseif (iz == 8 .and. nn == 3) then
       tiny_atom_type = 83 ! atom 83 O "O+ Trivalent" 8 16.000 3
    elseif (iz == 9 .and. nn == 0) then
       tiny_atom_type = 90 ! atom 90 F "F- Ion" 9 18.000 0
    elseif (iz == 9 .and. nn == 1) then
       tiny_atom_type = 91 ! atom 91 F "F Monovalent" 9 18.000 1
    elseif (iz == 10 .and. nn == 0) then
       tiny_atom_type = 100 ! atom 100 Ne "Ne Atom" 10 20.200 0
    elseif (iz == 11 .and. nn == 0) then
       tiny_atom_type = 110 ! atom 110 Na "Na+ Ion" 11 23.000 0
    elseif (iz == 12 .and. nn == 0) then
       tiny_atom_type = 120 ! atom 120 Mg "Mg+2 Ion" 12 24.300 0
    elseif (iz == 13 .and. nn == 0) then
       tiny_atom_type = 130 ! atom 130 Al "Al+3 Ion" 13 27.000 0
    elseif (iz == 14 .and. nn == 4) then
       tiny_atom_type = 144 ! atom 144 Si "Si Tetravalent" 14 28.100 4
    elseif (iz == 15 .and. nn == 3) then
       tiny_atom_type = 153 ! atom 153 P "P Trivalent" 15 31.000 3
    elseif (iz == 15 .and. nn == 4) then
       tiny_atom_type = 154 ! atom 154 P "P Tetravalent" 15 31.000 4
    elseif (iz == 15 .and. nn == 5) then
       tiny_atom_type = 155 ! atom 155 P "P Pentavalent" 15 31.000 5
    elseif (iz == 16 .and. nn == 1) then
       tiny_atom_type = 161 ! atom 161 S "S Monovalent" 16 32.000 1
    elseif (iz == 16 .and. nn == 2) then
       tiny_atom_type = 162 ! atom 162 S "S Divalent" 16 32.000 2
    elseif (iz == 16 .and. nn == 3) then
       tiny_atom_type = 163 ! atom 163 S "S Trivalent" 16 32.000 3
    elseif (iz == 16 .and. nn == 4) then
       tiny_atom_type = 164 ! atom 164 S "S Tetravalent" 16 32.000 4
    elseif (iz == 16 .and. nn == 6) then
       tiny_atom_type = 166 ! atom 166 S "S Hexavalent" 16 32.000 6
    elseif (iz == 17 .and. nn == 0) then
       tiny_atom_type = 170 ! atom 170 Cl "Cl- Ion" 17 35.500 0
    elseif (iz == 17 .and. nn == 1) then
       tiny_atom_type = 171 ! atom 171 Cl "Cl Monovalent" 17 35.500 1
    elseif (iz == 18 .and. nn == 0) then
       tiny_atom_type = 180 ! atom 180 Ar "Ar Atom" 18 39.900 0
    elseif (iz == 19 .and. nn == 0) then
       tiny_atom_type = 190 ! atom 190 K "K Ion" 19 39.100 0
    elseif (iz == 20 .and. nn == 0) then
       tiny_atom_type = 200 ! atom 200 Ca "Ca+2 Ion" 20 40.100 0
    elseif (iz == 35 .and. nn == 0) then
       tiny_atom_type = 350 ! atom 350 Br "Br- Ion" 35 79.000 0
    elseif (iz == 35 .and. nn == 1) then
       tiny_atom_type = 351 ! atom 351 Br "Br Monovalent" 35 79.000 1
    elseif (iz == 36 .and. nn == 0) then
       tiny_atom_type = 360 ! atom 360 Kr "Kr Atom" 36 83.800 0
    elseif (iz == 37 .and. nn == 0) then
       tiny_atom_type = 370 ! atom 370 Rb "Rb+ Ion" 37 85.500 0
    elseif (iz == 38 .and. nn == 0) then
       tiny_atom_type = 380 ! atom 380 Sr "Sr+2 Ion" 38 87.600 0
    elseif (iz == 53 .and. nn == 0) then
       tiny_atom_type = 530 ! atom 530 I "I- Ion" 53 126.900 0
    elseif (iz == 53 .and. nn == 1) then
       tiny_atom_type = 531 ! atom 531 I "I Monovalent" 53 126.900 1
    elseif (iz == 54 .and. nn == 0) then
       tiny_atom_type = 540 ! atom 540 Xe "Xe Atom" 54 131.300 0
    elseif (iz == 55 .and. nn == 0) then
       tiny_atom_type = 550 ! atom 550 Cs "Cs+ Ion" 55 132.900 0
    elseif (iz == 56 .and. nn == 0) then
       tiny_atom_type = 560 ! atom 560 Ba "Ba+2 Ion" 56 137.300 0
    else
       tiny_atom_type = 0
    endif

  end function tiny_atom_type

  !> Transforms the basis in x2c to the Delaunay reduced basis.
  !> x2c(:,i) are the Cartesian coordinates of lattice vector i.
  !> Return the four Delaunay vectors in crystallographic coordinates
  !> (rmat) cell, see 9.1.8 in ITC. If rbas is present, it contains
  !> the three shortest of the seven Delaunay lattice vectors that
  !> form a cell (useful to transform to one of the delaunay reduced
  !> cells). If errmsg is present, return errors in it instead of
  !> stopping.
  module subroutine delaunay_reduction(x2c,rmat,rbas,errmsg)
    use tools_math, only: det3, matinv
    use tools_io, only: faterr, ferror
    real*8, intent(in) :: x2c(3,3)
    real*8, intent(out) :: rmat(3,4)
    real*8, intent(out), optional :: rbas(3,3)
    character(len=:), allocatable, intent(out), optional :: errmsg

    integer :: i, j, k, iord(7)
    real*8 :: c2x(3,3), sc(4,4), xstar(3,7), xlen(7), dd
    logical :: again, ok

    real*8, parameter :: eps_scalar = 1d-10
    real*8, parameter :: eps_det = 1d-5

    if (present(errmsg)) errmsg = ""

    ! calculate the c2x matrix
    c2x = x2c
    call matinv(c2x,3)

    ! build the four Delaunay vectors
    rmat = 0d0
    do i = 1, 3
       rmat(i,i) = 1d0
       rmat(:,i) = matmul(x2c,rmat(:,i))
    end do
    rmat(:,4) = -(rmat(:,1)+rmat(:,2)+rmat(:,3))

    ! reduce until all the scalar products are negative or zero
    again = .true.
    sc = -1d0
    do while(again)
       do i = 1, 4
          do j = i+1, 4
             sc(i,j) = dot_product(rmat(:,i),rmat(:,j))
             sc(j,i) = sc(i,j)
          end do
       end do

       if (any(sc > eps_scalar)) then
          ai: do i = 1, 4
             aj: do j = i+1, 4
                if (sc(i,j) > eps_scalar) exit ai
             end do aj
          end do ai
          do k = 1, 4
             if (i == k .or. j == k) cycle
             rmat(:,k) = rmat(:,i) + rmat(:,k)
          end do
          rmat(:,i) = -rmat(:,i)
       else
          again = .false.
       end if
    end do

    if (present(rbas)) then
       xstar(:,1)  = rmat(:,1)
       xstar(:,2)  = rmat(:,2)
       xstar(:,3)  = rmat(:,3)
       xstar(:,4)  = rmat(:,4)
       xstar(:,5)  = rmat(:,1)+rmat(:,2)
       xstar(:,6)  = rmat(:,1)+rmat(:,3)
       xstar(:,7)  = rmat(:,2)+rmat(:,3)
       do i = 1, 7
          xlen(i) = norm2(xstar(:,i))
          iord(i) = i
       end do
       call qcksort(xlen,iord,1,7)
       rbas(:,1) = xstar(:,iord(1))
       ok = .false.
       iloop: do i = 2, 7
          rbas(:,2) = xstar(:,iord(i))
          do j = i+1, 7
             rbas(:,3) = xstar(:,iord(j))
             dd = det3(rbas) / (xlen(iord(1)) * xlen(iord(i)) * xlen(iord(j)))
             if (abs(dd) > eps_det) then
                ok = .true.
                exit iloop
             end if
          end do
       end do iloop
       if (.not.ok) then
          if (present(errmsg)) then
             errmsg = "could not find reduced basis"
             return
          end if
          call ferror("delaunay_reduction","could not find reduced basis",faterr)
       end if
       if (dd < 0d0) rbas = -rbas
       do i = 1, 3
          rbas(:,i) = matmul(c2x,rbas(:,i))
       end do
    end if

    do i = 1, 4
       rmat(:,i) = matmul(c2x,rmat(:,i))
    end do

  end subroutine delaunay_reduction

  !> Calculate the Wigner-Seitz cell associated with the lattice given by
  !> the crystallographic-to-Cartesian matrix m_x2c. Return a bunch of useful
  !> information if requested (see below).
  module subroutine wscell(m_x2c,doreduction,nf,nv,mnfv,iside,nside,x,ineighc,ineighx,area,&
     isortho,m_xr2x,m_x2xr,m_xr2c,m_c2xr,n2_xr2x,n2_x2xr,n2_xr2c,n2_c2xr,ineighxr,&
     isortho_del,errmsg)
    use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_loc
    use tools_math, only: cross, matinv, mnorm2
    use tools_io, only: ferror, faterr
    use param, only: eye
    real*8, intent(in) :: m_x2c(3,3) !< x2c matrix for the lattice
    logical, intent(in) :: doreduction !< whether to do the lattice reduction
    integer, intent(out), optional :: nf !< number of facets in the WS cell
    integer, intent(out), optional :: nv !< number of vertices
    integer, intent(out), optional :: mnfv !< maximum number of vertices per facet
    integer, allocatable, intent(inout), optional :: iside(:,:) !< sides of the WS faces
    integer, allocatable, intent(inout), optional :: nside(:) !< number of sides of WS faces
    real*8, allocatable, intent(inout), optional :: x(:,:) !< vertices of the WS cell (cryst. coords.)
    real*8, allocatable, intent(inout), optional :: ineighc(:,:) !< WS neighbor lattice points (Cart. coords.)
    integer, allocatable, intent(inout), optional :: ineighx(:,:) !< WS neighbor lattice points (cryst. coords.)
    real*8, allocatable, intent(inout), optional :: area(:) !< area of the WS facets
    logical, intent(out), optional :: isortho !< is the cell orthogonal?
    real*8, intent(out), optional :: m_xr2x(3,3) !< reduced cryst -> input cryst matrix
    real*8, intent(out), optional :: m_x2xr(3,3) !< input cryst -> reduced cryst matrix
    real*8, intent(out), optional :: m_xr2c(3,3) !< reduced cryst -> input cartesian matrix
    real*8, intent(out), optional :: m_c2xr(3,3) !< cartesian -> reduced cryst matrix
    real*8, intent(out), optional :: n2_xr2x !< norm2 of reduced cryst -> input cryst
    real*8, intent(out), optional :: n2_x2xr !< norm2 of input cryst -> reduced cryst
    real*8, intent(out), optional :: n2_xr2c !< norm2 of reduced cryst -> input cartesian
    real*8, intent(out), optional :: n2_c2xr !< norm2 of cartesian -> reduced cryst
    integer, allocatable, intent(inout), optional :: ineighxr(:,:) !< WS neighbor lattice points (del cell, cryst.)
    logical, intent(out), optional :: isortho_del !< is the reduced cell orthogonal?
    character(len=:), allocatable, intent(out), optional :: errmsg !< if present, return errors here instead of stopping

    interface
       ! The definitions and documentation for these functions are in doqhull.c
       subroutine runqhull_voronoi_step1(n,xstar,nf,nv,mnfv,ctx,ier) bind(c)
         use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr
         integer(c_int), value :: n
         real(c_double) :: xstar(3,n)
         integer(c_int) :: nf, nv, mnfv
         type(c_ptr) :: ctx
         integer(c_int) :: ier
       end subroutine runqhull_voronoi_step1
       subroutine runqhull_voronoi_step2(nf,nv,mnfv,ivws,xvws,nfvws,fvws,ctx) bind(c)
         use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr
         integer(c_int), value :: nf, nv, mnfv
         integer(c_int) :: ivws(nf)
         real(c_double) :: xvws(3,nv)
         integer(c_int) :: nfvws(mnfv)
         integer(c_int) :: fvws(mnfv)
         type(c_ptr), value :: ctx
       end subroutine runqhull_voronoi_step2
    end interface

    real*8, parameter :: eps_dnorm = 1d-5 !< minimum lattice vector length

    integer :: i, j, k
    real*8 :: av(3), bary(3), rmat(3,4)
    integer(c_int) :: n
    real(c_double) :: xstar(3,14)
    integer(c_int), allocatable :: ivws(:)
    real(c_double), allocatable :: xvws(:,:)
    real*8 :: rdel(3,3), m_c2x(3,3)
    logical :: do2

    integer :: nf_ !< number of facets in the WS cell
    integer :: nv_ !< number of vertices
    integer :: mnfv_ !< maximum number of vertices per facet
    integer, allocatable :: iside_(:,:) !< sides of the WS faces
    integer, allocatable :: nside_(:) !< number of sides of WS faces
    real*8, allocatable :: x_(:,:) !< vertices of the WS cell (cryst. coords.)
    real*8, allocatable :: ineighc_(:,:) !< WS neighbor lattice points (Cart. coords.)
    integer, allocatable :: ineighx_(:,:) !< WS neighbor lattice points (cryst. coords.)
    real*8 :: m_xr2x_(3,3) !< reduced cryst -> input cryst matrix
    real*8 :: m_x2xr_(3,3) !< input cryst -> reduced cryst matrix
    real*8 :: m_xr2c_(3,3) !< reduced cryst -> input cartesian matrix
    real*8 :: m_c2xr_(3,3) !< cartesian -> reduced cryst matrix
    integer, allocatable :: ineighxr_(:,:) !< WS neighbor lattice points (del cell, cryst.)
    type(c_ptr), target :: ctx ! qhull result handle
    integer(c_int) :: ier ! qhull error flag

    ! delaunay reduction (sets errmsg, if present)
    call delaunay_reduction(m_x2c,rmat,rbas=rdel,errmsg=errmsg)
    if (present(errmsg)) then
       if (len_trim(errmsg) > 0) return
    end if

    ! construct star of lattice vectors -> use Delaunay reduction
    ! see 9.1.8 in ITC.
    n = 14
    xstar(:,1)  = rmat(:,1)
    xstar(:,2)  = rmat(:,2)
    xstar(:,3)  = rmat(:,3)
    xstar(:,4)  = rmat(:,4)
    xstar(:,5)  = rmat(:,1)+rmat(:,2)
    xstar(:,6)  = rmat(:,1)+rmat(:,3)
    xstar(:,7)  = rmat(:,2)+rmat(:,3)
    xstar(:,8)  = -(rmat(:,1))
    xstar(:,9)  = -(rmat(:,2))
    xstar(:,10) = -(rmat(:,3))
    xstar(:,11) = -(rmat(:,4))
    xstar(:,12) = -(rmat(:,1)+rmat(:,2))
    xstar(:,13) = -(rmat(:,1)+rmat(:,3))
    xstar(:,14) = -(rmat(:,2)+rmat(:,3))
    do i = 1, 14
       xstar(:,i) = matmul(m_x2c,xstar(:,i))
       if (norm2(xstar(:,i)) < eps_dnorm) then
          if (present(errmsg)) then
             errmsg = "Lattice vector too short. Please, check the unit cell definition."
             return
          end if
          call ferror("wigner","Lattice vector too short. Please, check the unit cell definition.",faterr)
       end if
    end do

    ! determine the WS cell
    call runqhull_voronoi_step1(n,xstar,nf_,nv_,mnfv_,ctx,ier)
    if (ier /= 0) then
       if (present(errmsg)) then
          errmsg = "qhull failed to compute the Wigner-Seitz cell."
          return
       end if
       call ferror("wigner","qhull failed to compute the Wigner-Seitz cell.",faterr)
    end if
    allocate(ivws(nf_),iside_(mnfv_,nf_),xvws(3,nv_),nside_(nf_))
    nside_ = 0
    call runqhull_voronoi_step2(nf_,nv_,mnfv_,ivws,xvws,nside_,iside_,ctx)
    if (present(nf)) nf = nf_
    if (present(nv)) nv = nv_
    if (present(mnfv)) mnfv = mnfv_
    if (present(iside)) iside = iside_
    if (present(nside)) nside = nside_

    ! vertices
    m_c2x = m_x2c
    call matinv(m_c2x,3)
    if (allocated(x_)) deallocate(x_)
    allocate(x_(3,nv_))
    do i = 1, nv_
       x_(:,i) = matmul(m_c2x,xvws(:,i))
    end do
    if (present(x)) x = x_

    ! relevant vector coordinates
    allocate(ineighc_(3,nf_),ineighx_(3,nf_))
    ineighc_ = 0
    ineighx_ = 0
    do i = 1, nf_
       ineighc_(:,i) = xstar(:,ivws(i))
       ineighx_(:,i) = nint(matmul(m_c2x,xstar(:,ivws(i))))
    end do
    if (present(ineighx)) ineighx = ineighx_
    if (present(ineighc)) ineighc = ineighc_

    ! area of the WS facets
    if (present(area)) then
       if (allocated(area)) deallocate(area)
       allocate(area(nf_))
       do i = 1, nf_
          ! lattice point
          bary = 0d0
          do j = 1, nside_(i)
             bary = bary + xvws(:,iside_(j,i))
          end do
          bary = 2d0 * bary / nside_(i)

          ! area of a convex polygon
          av = 0d0
          do j = 1, nside_(i)
             k = mod(j,nside_(i))+1
             av = av + cross(xvws(:,iside_(j,i)),xvws(:,iside_(k,i)))
          end do
          area(i) = 0.5d0 * abs(dot_product(bary,av) / norm2(bary))
       end do
    end if

    deallocate(ivws,xvws)

    ! is the cell orthogonal?
    if (present(isortho)) then
       isortho = (nf_ <= 6)
       if (isortho) then
          do i = 1, nf_
             isortho = isortho .and. (count(abs(ineighx_(:,i)) == 1) == 1) .and.&
                (count(abs(ineighx_(:,i)) == 0) == 2)
          end do
       end if
    end if

    do2 = present(m_xr2x) .or. present(m_x2xr) .or. present(m_c2xr) .or. present(m_xr2c) .or.&
       present(n2_xr2x) .or. present(n2_x2xr) .or. present(n2_xr2c) .or. present(n2_c2xr) .or.&
       present(isortho_del) .or. present(ineighxr)
    if (do2) then
       ! calculate the delaunay reduction parameters for shortest vector search
       if (doreduction) then
          m_xr2x_ = rdel
          m_x2xr_ = m_xr2x_
          call matinv(m_x2xr_,3)
       else
          m_xr2x_ = eye
          m_x2xr_ = eye
       end if
       m_xr2c_ = matmul(m_x2c,m_xr2x_)
       m_c2xr_ = m_xr2c_
       call matinv(m_c2xr_,3)
       if (present(m_xr2x)) m_xr2x = m_xr2x_
       if (present(m_x2xr)) m_x2xr = m_x2xr_
       if (present(m_c2xr)) m_c2xr = m_c2xr_
       if (present(m_xr2c)) m_xr2c = m_xr2c_

       ! n2_xr2x, n2_x2xr, n2_xr2c, n2_c2xr
       if (present(n2_xr2x)) n2_xr2x = mnorm2(m_xr2x_)
       if (present(n2_x2xr)) n2_x2xr = mnorm2(m_x2xr_)
       if (present(n2_xr2c)) n2_xr2c = mnorm2(m_xr2c_)
       if (present(n2_c2xr)) n2_c2xr = mnorm2(m_c2xr_)

       ! ineighxr
       if (present(isortho_del) .or. present(ineighxr)) then
          allocate(ineighxr_(3,nf_))
          do i = 1, nf_
             ineighxr_(:,i) = nint(matmul(ineighx_(:,i),m_x2xr_))
          end do
          if (present(ineighxr)) ineighxr = ineighxr_
       end if

       ! isortho_del
       if (present(isortho_del)) then
          isortho_del = .true.
          do i = 1, nf_
             isortho_del = isortho_del .and. (count(abs(ineighxr_(:,i)) == 1) == 1) .and.&
                (count(abs(ineighxr_(:,i)) == 0) == 2)
          end do
       end if
    end if

  end subroutine wscell

  !> Triangulate the points xv(3,n) as seen from the point xc, which
  !> is inside them: the points are projected on the unit sphere
  !> centered on xc and the faces of their convex hull, which are
  !> triangles, are returned in iface(3,nf) as the three points of
  !> each one (numbered from one, as in xv), counterclockwise seen
  !> from outside. A point on xc is in no triangle. ier is non-zero if
  !> the triangulation failed (which it does with three or fewer
  !> points); iface has no triangles then.
  module subroutine triangulate_points(xc,xv,iface,ier)
    use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr
    real*8, intent(in) :: xc(3)
    real*8, intent(in) :: xv(:,:)
    integer, allocatable, intent(out) :: iface(:,:)
    integer, intent(out) :: ier

    integer(c_int), allocatable :: iface_(:,:)
    integer(c_int) :: nf, ier_
    type(c_ptr) :: ctx

    interface
       ! The definitions and documentation for these functions are in doqhull.c
       subroutine runqhull_basintriangulate_step1(n,x0,xvert,nf,ctx,ier) bind(c)
         use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr
         integer(c_int), value :: n
         real(c_double), intent(in) :: x0(3)
         real(c_double), intent(in) :: xvert(3,n)
         integer(c_int) :: nf
         type(c_ptr) :: ctx
         integer(c_int) :: ier
       end subroutine runqhull_basintriangulate_step1
       subroutine runqhull_basintriangulate_step2(nf,iface,ctx) bind(c)
         use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr
         integer(c_int), value :: nf
         integer(c_int) :: iface(3,nf)
         type(c_ptr), value :: ctx
       end subroutine runqhull_basintriangulate_step2
    end interface

    ! step 1 makes the context even if it fails, and step 2 frees it,
    ! so both always run
    call runqhull_basintriangulate_step1(int(size(xv,2),c_int),xc,xv,nf,ctx,ier_)
    allocate(iface_(3,max(nf,1)))
    call runqhull_basintriangulate_step2(nf,iface_,ctx)
    ier = ier_
    if (ier /= 0) nf = 0
    allocate(iface(3,nf))
    if (nf > 0) iface = iface_(:,1:nf)

  end subroutine triangulate_points

  !> Find a primitive basis of the lattice generated by the cell
  !> vectors (the columns of m_x2c) and the ncv centering vectors cen
  !> (fractional, the zero vector included). The basis is chosen
  !> among the cell vectors and the centering vectors reduced to
  !> their nearest image, trying the shortest first. Returns the
  !> basis vectors (cartesian) as the columns of m_x2cp. If no basis
  !> is found, returns ok = .false. and m_x2cp = m_x2c.
  module subroutine primitive_lattice(m_x2c,ncv,cen,m_x2cp,ok)
    use tools_math, only: det3
    use param, only: eye
    real*8, intent(in) :: m_x2c(3,3)
    integer, intent(in) :: ncv
    real*8, intent(in) :: cen(3,ncv)
    real*8, intent(out) :: m_x2cp(3,3)
    logical, intent(out) :: ok

    real*8, parameter :: eps_zero = 1d-6 ! zero centering vector (fractional)
    real*8, parameter :: eps_det = 1d-4 ! relative tolerance in the primitive volume

    integer :: i, j, k, n
    integer, allocatable :: iord(:)
    real*8, allocatable :: xcand(:,:), dcand(:)
    real*8 :: xv(3), mm(3,3)

    ok = .false.
    m_x2cp = m_x2c
    if (ncv <= 1) then
       ok = .true.
       return
    end if

    ! candidate vectors (fractional) and their lengths
    allocate(xcand(3,ncv+3),dcand(ncv+3),iord(ncv+3))
    xcand(:,1:3) = eye
    n = 3
    do i = 1, ncv
       xv = cen(:,i) - nint(cen(:,i))
       if (all(abs(xv) < eps_zero)) cycle
       n = n + 1
       xcand(:,n) = xv
    end do
    do i = 1, n
       dcand(i) = norm2(matmul(m_x2c,xcand(:,i)))
       iord(i) = i
    end do
    call mergesort(dcand,iord,1,n)

    ! the first triple with the volume of the primitive cell
    do i = 1, n
       do j = i+1, n
          do k = j+1, n
             mm(:,1) = xcand(:,iord(i))
             mm(:,2) = xcand(:,iord(j))
             mm(:,3) = xcand(:,iord(k))
             if (abs(abs(det3(mm)) * ncv - 1d0) < eps_det) then
                m_x2cp = matmul(m_x2c,mm)
                ok = .true.
                return
             end if
          end do
       end do
    end do

  end subroutine primitive_lattice

end submodule proc
