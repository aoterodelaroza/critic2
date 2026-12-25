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

! The regions of the results of the atomic properties of a system
! (atprop_results) as data of the system: the field with the regions
! of a calculation on a grid, the surfaces of the basins of a
! bisection, and the field of each region that is drawn, which is one
! inside it and zero outside. The windows draw them. The charges and
! the values of the results are in the proc submodule (atprop_touch
! and the routines after it).
submodule (systems) atprop
  implicit none

  ! the name of the field with the regions of the results (atprop_store_regions)
  character(len=*), parameter :: region_field_name = "atomic regions"

  ! the field of a region from the grid points of the regions
  ! (basin_grid): the times the grid is smoothed, and the grid points
  ! of zeros around the region in it (more than the first)
  integer, parameter :: basin_nsmooth = 2
  integer, parameter :: basin_margin = basin_nsmooth + 1

  ! the surfaces of the basins of a bisection (atprop_store_surfaces,
  ! basin_grid_rays). A ray is cut where the reference field falls
  ! below basin_fcut (a.u.: the basin of an atom of a molecule has no
  ! end), found from its end in steps of basin_cutstep (bohr) and
  ! then with basin_cutiter bisections. The lengths of the rays are
  ! averaged around each direction with a Gaussian whose width is
  ! basin_sigma times the mean angle between rays. The grid of the
  ! basin has basin_ngrid(1) to basin_ngrid(2) points along its
  ! longest side, which is at least basin_minside (bohr), and the
  ! value goes from one to zero across the surface in 2*basin_ramp
  ! steps of the grid
  real*8, parameter :: basin_fcut = 1d-3
  real*8, parameter :: basin_cutstep = 0.25d0
  integer, parameter :: basin_cutiter = 8
  real*8, parameter :: basin_sigma = 0.6d0
  integer, parameter :: basin_ngrid(2) = (/40,64/)
  real*8, parameter :: basin_minside = 1d-2
  real*8, parameter :: basin_ramp = 1.5d0

  ! the box of a region differs from the cell by more than this
  ! (bohr): a grid on the cell (to 1d-2, init_geometry in grid3mod)
  ! is periodic
  real*8, parameter :: basin_notcell = 2d-2

  ! two positions (cryst. coords.) are those of the same region if
  ! they differ by less than this (atprop_region_at: an object keeps
  ! the position of its region as the results give it)
  real*8, parameter :: region_xeps = 1d-6

  !xx! private procedures
  ! function ref_above(isys,x) result(ok)
  ! subroutine region_index(isys,ioff,idx,errmsg)
  ! function basin_rays(isys,i) result(ok)
  ! subroutine basin_grid(isys,i,ioff,idx,g,x0,x2cl,errmsg)
  ! subroutine surface_table(s)
  ! subroutine surface_triangles(s)
  ! subroutine basin_grid_rays(isys,i,g,x0,x2cl,errmsg)

contains

  !> What a region of the results of system isys is called: a basin
  !> (those of the attractors of the reference field) or a region.
  module function atprop_region_word(isys) result(word)
    integer, intent(in) :: isys
    character(len=:), allocatable :: word

    word = "Region"
    if (sysc(isys)%atprop%r%ireg == atprop_reg_basins) word = "Basin"

  end function atprop_region_word

  !> The name of region i of the results of system isys, for its
  !> field and its object: "Basin 3 (Mg1)".
  module function atprop_basin_name(isys,i) result(name)
    use tools_io, only: string
    integer, intent(in) :: isys, i
    character(len=:), allocatable :: name

    associate(r => sysc(isys)%atprop%r)
      name = atprop_region_word(isys) // " " // string(i)
      if (r%ireg /= atprop_reg_iso .and. len_trim(r%name(i)) > 0) name = name // " (" // trim(r%name(i)) // ")"
    end associate

  end function atprop_basin_name

  !> Make the regions of the grid calculation that just ended in
  !> system isys (bas, from intgrid_compute) a grid field of the
  !> system: the number of the region of each point of the grid, as
  !> the results of the system number them (0 = none: outside the
  !> isosurfaces, or in the basin of a maximum that was discarded).
  !> It takes the place of the field of the previous results (oldref)
  !> if that one is still there, and the results of the system point
  !> to it. Hirshfeld has no regions: the field of the previous
  !> results is unloaded.
  module subroutine atprop_store_regions(isys,bas,oldref)
    use integration, only: imtype_hirshfeld
    use types, only: basindat
    integer, intent(in) :: isys
    type(basindat), intent(in) :: bas
    type(field_ref), intent(in) :: oldref

    integer :: id
    real*8, allocatable :: g(:,:,:)
    character(len=:), allocatable :: errmsg, name

    associate(r => sysc(isys)%atprop%r)
      r%regref = field_ref()
      if (.not.allocated(bas%idg) .or. bas%imtype == imtype_hirshfeld) then
         if (oldref%ok(sys(isys))) call sys(isys)%unload_field(oldref%id)
         return
      end if

      ! the regions (a point that the Yu-Trinkle method shares
      ! between basins is in the one that the kernel gives it to)
      allocate(g(size(bas%idg,1),size(bas%idg,2),size(bas%idg,3)))
      where (bas%idg < 0 .or. bas%idg > r%nattr)
         g = 0d0
      elsewhere
         g = real(bas%idg,8)
      end where

      ! the field: the one of the previous results with these values
      ! if it has this grid, or a new one, which gives the value of
      ! the nearest grid point
      name = region_field_name // " (" // r%method // ")"
      id = -1
      if (oldref%ok(sys(isys))) then
         if (replace_grid_field(isys,oldref%id,g)) then
            id = oldref%id
            sys(isys)%f(id)%name = "<generated>, grid: " // name
         else
            call sys(isys)%unload_field(oldref%id)
         end if
      end if
      if (id < 0) then
         id = load_grid_field(isys,name,g,(/0d0,0d0,0d0/),sys(isys)%c%m_x2c)
         if (.not.sys(isys)%goodfield(id)) return
         call sys(isys)%set_field_options(id,"nearest",errmsg)
      end if
      call r%regref%set(sys(isys),id)
    end associate

  end subroutine atprop_store_regions

  !> Keep the surfaces of the basins of the bisection that just ended
  !> in system isys (srf, from integrals_compute: the rays from each
  !> attractor of bas0, in the frame of its critical point of the
  !> non-equivalent list) in the results of the system, whose regions
  !> are the attractors of bas (bisect_expand): the rays of each
  !> surface, and for each region its surface and the rotation of the
  !> symmetry operation that takes the critical point of the surface
  !> to it. They are the surfaces that are drawn: a ray that ends
  !> where the reference field is not above basin_fcut is cut back to
  !> where it is, the last time along the ray, if it is anywhere (the
  !> basin of an atom of a molecule has no end; the integrals are
  !> those of the whole basin).
  module subroutine atprop_store_surfaces(isys,bas0,srf,bas)
    use surface, only: minisurf
    use types, only: basindat
    integer, intent(in) :: isys
    type(basindat), intent(in) :: bas0, bas
    type(minisurf), intent(in) :: srf(:)

    integer :: i, j, k, n, nv
    integer, allocatable :: imap(:)
    real*8 :: xc(3), u(3), r0, r1, rm, rot(3,3)

    if (size(srf) == 0) return
    associate(r => sysc(isys)%atprop%r, f => sys(isys)%f(sys(isys)%iref), c => sys(isys)%c)
      allocate(r%srf(size(srf)),r%isrf(r%nattr),r%srfrot(9,r%nattr),imap(f%ncp))
      r%isrf = 0
      r%srfrot = 0d0
      imap = 0

      ! the rays of each surface
      do n = 1, size(srf)
         j = bas0%icp(n)
         nv = srf(n)%nv
         if (j < 1 .or. j > f%ncpcel) nv = 0
         allocate(r%srf(n)%ray(4,nv))
         if (nv == 0) cycle
         imap(f%cpcel(j)%idx) = n
         xc = c%x2c(f%cp(f%cpcel(j)%idx)%x)

         !$omp parallel do private(u,r0,r1,rm,k) schedule(dynamic)
         do i = 1, nv
            u = (/sin(srf(n)%th(i)) * cos(srf(n)%ph(i)),sin(srf(n)%th(i)) * sin(srf(n)%ph(i)),cos(srf(n)%th(i))/)
            r%srf(n)%ray(1:3,i) = u
            r%srf(n)%ray(4,i) = srf(n)%r(i)
            if (srf(n)%r(i) <= 0d0) cycle
            if (ref_above(isys,xc + srf(n)%r(i) * u)) cycle

            ! back along the ray until the field is above, then bisect
            r1 = srf(n)%r(i)
            do while (r1 > 0d0)
               r0 = max(r1 - basin_cutstep,0d0)
               if (ref_above(isys,xc + r0 * u)) then
                  do k = 1, basin_cutiter
                     rm = 0.5d0 * (r0 + r1)
                     if (ref_above(isys,xc + rm * u)) then
                        r0 = rm
                     else
                        r1 = rm
                     end if
                  end do
                  r%srf(n)%ray(4,i) = 0.5d0 * (r0 + r1)
                  exit
               end if
               r1 = r0
            end do
         end do
         !$omp end parallel do
      end do

      ! the surface of each region, and its rotation
      do i = 1, r%nattr
         j = bas%icp(i)
         if (j < 1 .or. j > f%ncpcel) cycle
         n = imap(f%cpcel(j)%idx)
         if (n == 0) cycle
         r%isrf(i) = n
         rot = matmul(c%m_x2c,matmul(c%rotm(:,1:3,f%cpcel(j)%ir),c%m_c2x))
         r%srfrot(:,i) = reshape(rot,(/9/))
      end do
    end associate

  end subroutine atprop_store_surfaces

  !> Make the fields of the regions in list of the results of system
  !> isys that have none: the field that the surface of a region is
  !> drawn from, one inside the region and zero outside, from the rays
  !> of its surface in the results of a bisection and otherwise from
  !> the grid points of the regions. The results point to them. A
  !> region that has nothing to make it from (no surface, or no points
  !> of the grid: the basin of an atom that is not a maximum of the
  !> reference field) is left without one and counted in nempty.
  !> errmsg is not empty if a field could not be made: the regions
  !> after that one in the list are not tried.
  module subroutine atprop_basin_fields(isys,list,nempty,errmsg)
    integer, intent(in) :: isys
    integer, intent(in) :: list(:)
    integer, intent(out) :: nempty
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: i, k, id
    logical :: hassrf
    real*8 :: x0(3), x2cl(3,3)
    real*8, allocatable :: g(:,:,:)
    integer, allocatable :: ioff(:), idx(:)

    nempty = 0
    errmsg = ""
    associate(r => sysc(isys)%atprop%r)
      hassrf = allocated(r%srf)
      do k = 1, size(list)
         i = list(k)
         if (i < 1 .or. i > r%nattr) cycle
         if (r%basref(i)%ok(sys(isys))) cycle

         ! the grid of the region (the grid points of the regions are
         ! found the first time they are needed)
         if (hassrf) then
            if (.not.basin_rays(isys,i)) then
               nempty = nempty + 1
               cycle
            end if
            call basin_grid_rays(isys,i,g,x0,x2cl,errmsg)
         else
            if (.not.allocated(ioff)) then
               call region_index(isys,ioff,idx,errmsg)
               if (len(errmsg) > 0) return
            end if
            if (ioff(i+1) == ioff(i)) then
               nempty = nempty + 1
               cycle
            end if
            call basin_grid(isys,i,ioff,idx,g,x0,x2cl,errmsg)
         end if
         if (len(errmsg) > 0) return

         ! the field
         id = load_grid_field(isys,atprop_basin_name(isys,i),g,x0,x2cl)
         if (.not.sys(isys)%goodfield(id)) then
            errmsg = "The field of " // atprop_basin_name(isys,i) // " could not be made"
            return
         end if
         call r%basref(i)%set(sys(isys),id)
      end do
    end associate

  end subroutine atprop_basin_fields

  !> The surface of region i of the results of system isys as a mesh
  !> of triangles, for the regions that have one: those of a bisection
  !> (basin_rays), whose mesh has the end of each ray that found the
  !> surface as a vertex, with the triangles of the directions of the
  !> rays on the sphere (surface_triangles, made here the first time).
  !> x(3,nv) are the vertices (cell-frame Cartesian), nrm(3,nv) the
  !> unit normal of the surface at each one, pointing out (from the
  !> triangles around it, by area) and idx(3,nf) the vertices of each
  !> triangle (from one), counterclockwise seen from outside; a vertex
  !> may be in no triangle. errmsg is not empty, and x, nrm and idx
  !> are not allocated, if the region has no surface, it could not be
  !> made into triangles or it is too small to draw. Not for several
  !> threads at once: the triangles are kept in the surface, which
  !> the equivalent regions share.
  module subroutine atprop_region_mesh(isys,i,x,nrm,idx,errmsg)
    use tools_math, only: det3, cross
    integer, intent(in) :: isys, i
    real*8, allocatable, intent(out) :: x(:,:), nrm(:,:)
    integer, allocatable, intent(out) :: idx(:,:)
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: j, k, nv
    real*8 :: rot(3,3), xa(3), v(3), d

    errmsg = "The surface of " // atprop_basin_name(isys,i) // " is not there: calculate again"
    if (.not.basin_rays(isys,i)) return
    associate(r => sysc(isys)%atprop%r, c => sys(isys)%c, s => sysc(isys)%atprop%r%srf(sysc(isys)%atprop%r%isrf(i)))
      if (.not.allocated(s%ray)) return
      if (.not.allocated(s%tri)) call surface_triangles(s)
      if (size(s%tri,2) == 0) then
         errmsg = "The surface of " // atprop_basin_name(isys,i) // " could not be made into triangles"
         return
      end if

      ! the vertices: the ends of the rays that found the surface, as
      ! the region has them (the surface is that of an equivalent
      ! attractor, rotated)
      rot = reshape(r%srfrot(:,i),(/3,3/))
      xa = c%x2c(r%x(:,i))
      allocate(x(3,count(s%ray(4,:) > 0d0)))
      nv = 0
      do j = 1, size(s%ray,2)
         if (.not.(s%ray(4,j) > 0d0)) cycle
         nv = nv + 1
         x(:,nv) = xa + s%ray(4,j) * matmul(rot,s%ray(1:3,j))
      end do
      if (maxval(maxval(x,2) - minval(x,2)) < basin_minside) then
         deallocate(x)
         errmsg = "The surface of " // atprop_basin_name(isys,i) // " is too small to draw"
         return
      end if

      ! the triangles (an improper rotation turns them over)
      idx = s%tri
      if (det3(rot) < 0d0) idx((/2,3/),:) = idx((/3,2/),:)

      ! the normals: the sum of those of the triangles around each
      ! vertex, each with the area of its triangle; a vertex with no
      ! triangle, or with triangles that cancel, has the direction of
      ! its ray
      allocate(nrm(3,nv))
      nrm = 0d0
      do k = 1, size(idx,2)
         v = cross(x(:,idx(2,k)) - x(:,idx(1,k)),x(:,idx(3,k)) - x(:,idx(1,k)))
         do j = 1, 3
            nrm(:,idx(j,k)) = nrm(:,idx(j,k)) + v
         end do
      end do
      do j = 1, nv
         d = norm2(nrm(:,j))
         if (d < 1d-12) then
            nrm(:,j) = x(:,j) - xa
            d = norm2(nrm(:,j))
         end if
         nrm(:,j) = nrm(:,j) / max(d,1d-40)
      end do
    end associate
    errmsg = ""

  end subroutine atprop_region_mesh

  !> The regions of the results of system isys that have a surface
  !> that atprop_region_mesh can make a mesh of (those of a bisection
  !> with enough rays that found the surface, less those whose
  !> triangles could not be made), in order. None if the results are
  !> not those of the geometry the system has now.
  module subroutine atprop_mesh_regions(isys,list)
    integer, intent(in) :: isys
    integer, allocatable, intent(out) :: list(:)

    integer :: i, n
    logical :: ok

    allocate(list(0))
    if (.not.atprop_current(isys)) return
    associate(r => sysc(isys)%atprop%r)
      deallocate(list)
      allocate(list(r%nattr))
      n = 0
      do i = 1, r%nattr
         if (.not.basin_rays(isys,i)) cycle
         associate(s => r%srf(r%isrf(i)))
           ok = allocated(s%ray)
           if (ok) ok = (count(s%ray(4,:) > 0d0) >= 4)
           if (ok .and. allocated(s%tri)) ok = (size(s%tri,2) > 0)
         end associate
         if (.not.ok) cycle
         n = n + 1
         list(n) = i
      end do
      list = list(1:n)
    end associate

  end subroutine atprop_mesh_regions

  !> The region of the results of system isys that is at position x
  !> (cryst. coords., as the results have it), which is how an object
  !> that draws a region knows it in the results the system has now.
  !> Zero if there is none, or the results are not those of the
  !> geometry the system has now.
  module function atprop_region_at(isys,x) result(i)
    integer, intent(in) :: isys
    real*8, intent(in) :: x(3)
    integer :: i

    integer :: j

    i = 0
    if (.not.atprop_current(isys)) return
    associate(r => sysc(isys)%atprop%r)
      if (.not.allocated(r%x)) return
      do j = 1, min(r%nattr,size(r%x,2))
         if (all(abs(r%x(:,j) - x) < region_xeps)) then
            i = j
            return
         end if
      end do
    end associate

  end function atprop_region_at

  !> Whether field id of system isys can be the field of the regions
  !> of results with nat regions (atprop_store_regions): a grid on the
  !> whole cell with the numbers of the regions.
  module function atprop_region_field_ok(isys,id,nat) result(ok)
    use fieldmod, only: type_grid
    integer, intent(in) :: isys, id, nat
    logical :: ok

    ok = sys(isys)%goodfield(id,type=type_grid)
    if (.not.ok) return
    associate(g => sys(isys)%f(id)%grid)
      ok = g%isinit .and. .not.g%partial .and. allocated(g%f)
      if (ok) ok = all(g%f >= 0d0 .and. g%f <= real(nat,8) .and. g%f == anint(g%f))
    end associate

  end function atprop_region_field_ok

  !> Whether field id of system isys can be the field of a region
  !> that is drawn (atprop_basin_fields): a grid on a part of the cell.
  module function atprop_basin_field_ok(isys,id) result(ok)
    use fieldmod, only: type_grid
    integer, intent(in) :: isys, id
    logical :: ok

    ok = sys(isys)%goodfield(id,type=type_grid)
    if (ok) ok = sys(isys)%f(id)%grid%isinit .and. sys(isys)%f(id)%grid%partial

  end function atprop_basin_field_ok

  !xx! private procedures

  !> Whether the reference field of system isys can be evaluated at x
  !> (cell-frame Cartesian) and its value there is at least
  !> basin_fcut. Thread-safe.
  function ref_above(isys,x) result(ok)
    integer, intent(in) :: isys
    real*8, intent(in) :: x(3)
    logical :: ok

    real*8 :: fv

    fv = sys(isys)%f(sys(isys)%iref)%grd0(x,.not.sys(isys)%c%ismolecule,ok)
    ok = ok .and. (fv >= basin_fcut)

  end function ref_above

  !> The grid points of each region of the results of system isys,
  !> from the field of the regions, in two passes over the grid:
  !> those of region i are idx(ioff(i)+1:ioff(i+1)), each one as its
  !> position in the grid in array element order (from one). errmsg
  !> is not empty if the field is gone.
  subroutine region_index(isys,ioff,idx,errmsg)
    integer, intent(in) :: isys
    integer, allocatable, intent(out) :: ioff(:), idx(:)
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: i, j, k, l, m, li, nat
    integer, allocatable :: ipos(:)

    errmsg = "The field with the regions of the results is not there: calculate again"
    associate(r => sysc(isys)%atprop%r)
      if (.not.r%regref%ok(sys(isys))) return
      nat = r%nattr
      associate(gr => sys(isys)%f(r%regref%id)%grid)
        allocate(ioff(nat+1),ipos(nat))
        ioff = 0
        do l = 1, gr%n(3)
           do k = 1, gr%n(2)
              do j = 1, gr%n(1)
                 m = nint(gr%f(j,k,l))
                 if (m >= 1 .and. m <= nat) ioff(m+1) = ioff(m+1) + 1
              end do
           end do
        end do
        do i = 1, nat
           ioff(i+1) = ioff(i+1) + ioff(i)
        end do
        ipos = ioff(1:nat)
        allocate(idx(ioff(nat+1)))
        li = 0
        do l = 1, gr%n(3)
           do k = 1, gr%n(2)
              do j = 1, gr%n(1)
                 li = li + 1
                 m = nint(gr%f(j,k,l))
                 if (m < 1 .or. m > nat) cycle
                 ipos(m) = ipos(m) + 1
                 idx(ipos(m)) = li
              end do
           end do
        end do
      end associate
    end associate
    errmsg = ""

  end subroutine region_index

  !> Whether region i of the results of system isys has a surface of
  !> rays (the bisection), which its grid is made from.
  function basin_rays(isys,i) result(ok)
    integer, intent(in) :: isys, i
    logical :: ok

    associate(r => sysc(isys)%atprop%r)
      ok = allocated(r%srf) .and. allocated(r%isrf) .and. i >= 1 .and. i <= r%nattr
      if (ok) ok = (r%isrf(i) >= 1 .and. r%isrf(i) <= size(r%srf))
    end associate

  end function basin_rays

  !> The grid of region i of the results of system isys, from the
  !> grid points of the regions (ioff, idx, from region_index): one
  !> at the grid points of the region and zero at the others, on the
  !> points of the grid of the regions in a box of the cell around
  !> the region, with basin_margin points of zeros around it, and
  !> then averaged with the neighbors along each axis (weights 1/4,
  !> 1/2, 1/4) basin_nsmooth times, so that the isosurface at one half
  !> does not have the steps of the grid. The region is whole: each of
  !> its points is the copy nearest to the position of the region (the
  !> attractor, the atom). Returns the origin of the box (cryst.) and
  !> its matrix (cell-frame Cartesian), as load_grid_field takes them;
  !> errmsg is not empty if there is no grid.
  subroutine basin_grid(isys,i,ioff,idx,g,x0,x2cl,errmsg)
    integer, intent(in) :: isys, i
    integer, intent(in) :: ioff(:), idx(:)
    real*8, allocatable, intent(out) :: g(:,:,:)
    real*8, intent(out) :: x0(3), x2cl(3,3)
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: k, m, li, np, n(3), q0(3), nn(3)
    integer, allocatable :: q(:,:)
    real*8 :: xd(3), d2
    real*8, allocatable :: g0(:,:,:)

    x0 = 0d0
    x2cl = 0d0
    errmsg = "The field with the regions of the results is not there: calculate again"
    associate(r => sysc(isys)%atprop%r, c => sys(isys)%c)
      if (.not.r%regref%ok(sys(isys))) return
      n = sys(isys)%f(r%regref%id)%grid%n

      ! the points of the region, in grid steps from the origin of
      ! the cell
      np = ioff(i+1) - ioff(i)
      if (np == 0) then
         errmsg = atprop_basin_name(isys,i) // " has no points of the grid"
         return
      end if
      allocate(q(3,np))
      do m = 1, np
         li = idx(ioff(i)+m) - 1
         xd = real((/mod(li,n(1)),mod(li/n(1),n(2)),li/(n(1)*n(2))/),8) / real(n,8) - r%x(:,i)
         call c%shortest(xd,d2)
         q(:,m) = nint((r%x(:,i) + c%c2x(xd)) * real(n,8))
      end do

      ! the box
      q0 = minval(q,2) - basin_margin
      nn = maxval(q,2) + basin_margin - q0 + 1
      if (all(nn == n)) nn(1) = nn(1) + max(1,ceiling(basin_notcell * real(n(1),8) / norm2(c%m_x2c(:,1))))
      allocate(g(nn(1),nn(2),nn(3)))
      g = 0d0
      do m = 1, np
         g(q(1,m)-q0(1)+1,q(2,m)-q0(2)+1,q(3,m)-q0(3)+1) = 1d0
      end do
      do m = 1, basin_nsmooth
         g0 = g
         g(2:nn(1)-1,:,:) = 0.25d0 * (g0(1:nn(1)-2,:,:) + g0(3:nn(1),:,:)) + 0.5d0 * g0(2:nn(1)-1,:,:)
         g0 = g
         g(:,2:nn(2)-1,:) = 0.25d0 * (g0(:,1:nn(2)-2,:) + g0(:,3:nn(2),:)) + 0.5d0 * g0(:,2:nn(2)-1,:)
         g0 = g
         g(:,:,2:nn(3)-1) = 0.25d0 * (g0(:,:,1:nn(3)-2) + g0(:,:,3:nn(3))) + 0.5d0 * g0(:,:,2:nn(3)-1)
      end do
      x0 = real(q0,8) / real(n,8)
      do k = 1, 3
         x2cl(:,k) = c%m_x2c(:,k) * real(nn(k),8) / real(n(k),8)
      end do
    end associate
    errmsg = ""

  end subroutine basin_grid

  !> Make the table of surface s: the distance to the surface in the
  !> directions of a table of the polar and azimuthal angles, of about
  !> two steps per ray, as the average of the lengths of the rays
  !> around each direction with Gaussian weights in the angle (the
  !> nearest ray, where none is near). No table if there are no rays.
  subroutine surface_table(s)
    use param, only: pi, tpi
    type(atprop_surface), intent(inout) :: s

    integer :: ia, ib, j, nv, nth, nph
    real*8 :: u(3), th, ph, sig2, sw, swr, wgt, cs, csbest, rbest, a2

    ! the weight of a ray beyond this exponent is zero
    real*8, parameter :: maxexp = 30d0

    if (allocated(s%tab)) deallocate(s%tab)
    nv = count(s%ray(4,:) > 0d0)
    if (nv == 0) return
    nth = min(max(nint(sqrt(pi * real(nv,8))),12),120)
    nph = 2 * nth
    sig2 = (basin_sigma**2) * 4d0 * pi / real(nv,8)
    allocate(s%tab(0:nth,0:nph))
    !$omp parallel do private(ib,j,th,ph,u,sw,swr,csbest,rbest,cs,a2,wgt) schedule(dynamic)
    do ia = 0, nth
       th = pi * real(ia,8) / real(nth,8)
       do ib = 0, nph-1
          ph = tpi * real(ib,8) / real(nph,8)
          u = (/sin(th) * cos(ph),sin(th) * sin(ph),cos(th)/)
          sw = 0d0
          swr = 0d0
          csbest = -2d0
          rbest = 0d0
          do j = 1, size(s%ray,2)
             if (s%ray(4,j) <= 0d0) cycle
             cs = dot_product(u,s%ray(1:3,j))
             if (cs > csbest) then
                csbest = cs
                rbest = s%ray(4,j)
             end if
             ! (the square of the chord: the square of the angle, for the rays that count)
             a2 = 2d0 * max(1d0 - cs,0d0) / sig2
             if (a2 > maxexp) cycle
             wgt = exp(-a2)
             sw = sw + wgt
             swr = swr + wgt * s%ray(4,j)
          end do
          if (sw > 0d0) then
             s%tab(ia,ib) = swr / sw
          else
             s%tab(ia,ib) = rbest
          end if
       end do
       s%tab(ia,nph) = s%tab(ia,0)
    end do
    !$omp end parallel do

  end subroutine surface_table

  !> Make the triangles of surface s, which has rays: those of the
  !> convex hull of the directions of its rays that found the surface,
  !> which are points of the unit sphere, so the hull has them all and
  !> its faces are their triangulation on the sphere. Each triangle
  !> has the rays at its corners, numbered over those that found the
  !> surface, counterclockwise seen from outside. No triangles (a list
  !> of none, so that it is not tried again) if the rays are too few
  !> or the hull could not be made.
  subroutine surface_triangles(s)
    use tools, only: triangulate_points
    type(atprop_surface), intent(inout) :: s

    integer :: j, nv, ier
    real*8, allocatable :: u(:,:)

    if (allocated(s%tri)) deallocate(s%tri)
    nv = count(s%ray(4,:) > 0d0)
    if (nv >= 4) then
       ! the directions of the rays that found the surface, and their hull
       allocate(u(3,nv))
       nv = 0
       do j = 1, size(s%ray,2)
          if (.not.(s%ray(4,j) > 0d0)) cycle
          nv = nv + 1
          u(:,nv) = s%ray(1:3,j)
       end do
       call triangulate_points((/0d0,0d0,0d0/),u,s%tri,ier)
    end if
    if (allocated(s%tri)) then
       if (size(s%tri,2) < 4) deallocate(s%tri)
    end if
    if (.not.allocated(s%tri)) allocate(s%tri(3,0))

  end subroutine surface_triangles

  !> The grid of region i of the results of system isys from the rays
  !> of its surface (a bisection: basin_rays): one inside the surface
  !> and zero outside, going from one to zero across it in a few steps
  !> of the grid so that its isosurface at one half is the surface, on
  !> a box along the Cartesian axes around the attractor. The distance
  !> to the surface in a direction is that of the table of the surface
  !> (surface_table, made here the first time), in the frame of the
  !> surface. Returns the origin of the box (cryst.) and its matrix
  !> (cell-frame Cartesian), as load_grid_field takes them; errmsg is
  !> not empty if there is no surface, or it is too small to draw.
  subroutine basin_grid_rays(isys,i,g,x0,x2cl,errmsg)
    use tools_math, only: tosphere
    use param, only: pi, tpi
    integer, intent(in) :: isys, i
    real*8, allocatable, intent(out) :: g(:,:,:)
    real*8, intent(out) :: x0(3), x2cl(3,3)
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: j, k, l, ia, ib, nth, nph, nn(3), nside
    real*8 :: rot(3,3), v(3), xa(3), xlo(3), vmin(3), vmax(3), tp(2)
    real*8 :: th, ph, ft, fp, rr, d, h, w

    x0 = 0d0
    x2cl = 0d0
    errmsg = "The surface of " // atprop_basin_name(isys,i) // " is not there: calculate again"
    if (.not.basin_rays(isys,i)) return
    associate(r => sysc(isys)%atprop%r, c => sys(isys)%c, s => sysc(isys)%atprop%r%srf(sysc(isys)%atprop%r%isrf(i)))
      if (.not.allocated(s%ray)) return
      if (.not.allocated(s%tab)) call surface_table(s)
      if (.not.allocated(s%tab)) return
      rot = reshape(r%srfrot(:,i),(/3,3/))
      nth = ubound(s%tab,1)
      nph = ubound(s%tab,2)

      ! the box: that of the points of the surface in the table, in
      ! the frame of the region
      vmin = 0d0
      vmax = 0d0
      do ia = 0, nth
         th = pi * real(ia,8) / real(nth,8)
         do ib = 0, nph-1
            ph = tpi * real(ib,8) / real(nph,8)
            v = s%tab(ia,ib) * matmul(rot,(/sin(th) * cos(ph),sin(th) * sin(ph),cos(th)/))
            vmin = min(vmin,v)
            vmax = max(vmax,v)
         end do
      end do
      if (maxval(vmax - vmin) < basin_minside) then
         errmsg = "The surface of " // atprop_basin_name(isys,i) // " is too small to draw"
         return
      end if
      nside = min(max(nint(2d0 * sqrt(real(count(s%ray(4,:) > 0d0),8) / pi)),basin_ngrid(1)),basin_ngrid(2))
      h = maxval(vmax - vmin) / real(nside,8)
      w = basin_ramp * h
      xa = c%x2c(r%x(:,i))
      xlo = xa + vmin - (w + 2d0 * h)
      nn = ceiling((vmax - vmin + 2d0 * (w + 2d0 * h)) / h) + 1
      x2cl = 0d0
      do k = 1, 3
         x2cl(k,k) = real(nn(k),8) * h
      end do
      if (maxval(abs(x2cl - c%m_x2c)) <= basin_notcell) then
         nn(1) = nn(1) + max(1,ceiling(basin_notcell / h))
         x2cl(1,1) = real(nn(1),8) * h
      end if
      x0 = c%c2x(xlo)

      ! the grid
      allocate(g(nn(1),nn(2),nn(3)))
      !$omp parallel do private(j,k,d,tp,ft,fp,ia,ib,rr) schedule(static)
      do l = 1, nn(3)
         do k = 1, nn(2)
            do j = 1, nn(1)
               call tosphere(matmul(xlo + real((/j-1,k-1,l-1/),8) * h - xa,rot),d,tp)
               if (tp(2) < 0d0) tp(2) = tp(2) + tpi
               ft = tp(1) / pi * real(nth,8)
               ia = min(int(ft),nth-1)
               ft = ft - real(ia,8)
               fp = tp(2) / tpi * real(nph,8)
               ib = min(int(fp),nph-1)
               fp = fp - real(ib,8)
               rr = (1d0-ft) * ((1d0-fp) * s%tab(ia,ib) + fp * s%tab(ia,ib+1)) +&
                  ft * ((1d0-fp) * s%tab(ia+1,ib) + fp * s%tab(ia+1,ib+1))
               g(j,k,l) = min(max(0.5d0 + 0.5d0 * (rr - d) / w,0d0),1d0)
            end do
         end do
      end do
      !$omp end parallel do
    end associate
    errmsg = ""

  end subroutine basin_grid_rays

end submodule atprop
