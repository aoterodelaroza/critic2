! Copyright (c) 2019-2022 Alberto Otero de la Roza <aoterodelaroza@gmail.com>,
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

! ---- Coordinate systems used for scene rendering ----
! 1. Object coordinates: these are the coordinates local to the object.
!
! 1 -> 2 with MODEL MATRIX: The model matrix contains the scaling,
! rotation and translation necessary to bring the object to its size,
! position, and orientation in the scene.
!
! 2. World coordinates: the coordinates corresponding to the chemical
! system. Identical to the Cartesian coordinates (%r) used by
! critic2, in bohr.
!
! 2 -> 3 with WORLD MATRIX: a translation + rotation matrix that is
! used to rotate and translate all objects at the same time.
!
! 3. Transformed world coordinates (tworld): the world coordinates
! after rotation/translation of the whole scene
!
! 3 -> 4 with VIEW MATRIX: the view matrix is calculated from the
! camera position (s%campos), the vector that indicates the direction
! of the camera (s%camfront), and the up vector (s%camup) using the
! lookat routine.
!
! 4. Eye/view coordinates: coordinate system in which the camera is at
! (0,0,0) and points in the -z direction, with the up vector being
! the +y direction.
!
! 4 -> 5 with PROJECTION MATRIX: the projection matrix is constructed
! by selecting the visible region (fustrum) and mapping that into the
! -1:1 cube.
!
! 5. Clip coordinates: homogeneous coordinates where the "visible"
! space is between -w and +w.
!
! 5 -> 6 Divide by w
!
! 6. Normalized device coordinates (NDC): the visible region is
! between -1 and +1 in all directions.
!
! 6 -> 7 Scale the -1:1 rectangle to the texture size.
!   xtex = (0.5 * xndc + 0.5) * side
!
! 7. Texture coordinates: mapping of the NDC into texture pixels,
! between 0 and the side of the texture (Tx,Ty).
!
! 7 -> 8 !! texpos to mousepos transformation !!
!   texpos is (0,ty)   (tx,ty)
!                  +---+
!                  |   |
!                  +---+
!             (0,0)    (tx,0)
!   First, transform to normalized coordinates:
!     xnorm = 2 * tx/TX - 1
!     ynorm = 1 - 2 * ty/TY
!   norm  is (-1,-1)   (1,-1)
!                  +---+
!                  |   |
!                  +---+
!             (-1,1)   (1,1)
!   Then, transform to mouse coordinaes:
!     xmouse = xmin + 1/2 * (xmax-xmin) + 1/2 * xnorm * max(xmax-xmin,ymax-ymin)
!     ymouse = ymin + 1/2 * (ymax-ymin) + 1/2 * ynorm * max(xmax-xmin,ymax-ymin)
!   where (xmin,ymin) is the top left corner of the window and
!   (xmax,ymax) is the bottom right corner of the window.
!
! 8. Mouse coordinates: coordinates of the mouse on the screen as
! determined by imgui.
!

! ---- Standard camera movements in the critic2 GUI ----
!
! 1. Zoom (default: mouse wheel). First, transform the scene center
! to tworld coordinates. In tworld coordinates, calcualte the vector
! from the scene center to the camera and reduce it or extend
! it by a factor ("ratio"). Scale the resulting vector so the depth
! of the scene center in front of the camera is not shorter than
! min_zoom or longer than max_zoom. Move the camera to the new
! position indicated by this vector.
!
! 2. Drag (default: right button). The first time the texture is
! clicked, save the view coordinates corresponding to the mouse
! position, and the view matrix. The mouse is now moved with the right
! button down; the new texture position is also transformed to view
! coordinates.  Calculate the difference vector betwen the new and the
! old view coordinates and transform it to tworld coordinates using
! the saved view matrix. Move the camera by this vector.
!
! 3. Rotate (default: left button). The first time the texture is
! clicked, save the view and texture coordintes coordinates of the
! mouse position. When the mouse is moved, take the difference between
! the new position in view coordinates and the old position. The cross
! product of (0,0,1), which is camera front-pointing vector in view
! coordinates, with the difference vector gives the axis of rotation
! in view coordinates. For the angle, calculate the difference between
! the new and the old texture positions and divide by the side of the
! texture to normalize. The angle is this value multiplied by the
! sensitivity to rotation.
!
! 4. Rotate around perpendicular axis: the first time the scene is
! clicked, save the scene center in texture coordinates and
! the normalized difference vector between the mouse position and the
! scene center, also in texture coordinates. When the mouse is moved,
! calculate the normalized difference vector wrt the scene center
! with the new position and then the angle between this vector
! and the saved one. The camera is rotated around its front-pointing
! vector by this angle.
!

! Scene object and GL rendering utilities
submodule (scenes) proc
  use global, only: new_uid
  implicit none

  ! some math parameters
  real(c_float), parameter :: zero = 0._c_float
  real(c_float), parameter :: one = 1._c_float
  real(c_float), parameter :: eye4(4,4) = reshape((/&
     one,zero,zero,zero,&
     zero,one,zero,zero,&
     zero,zero,one,zero,&
     zero,zero,zero,one/),shape(eye4))

  !xx! private procedures: low-level draws
  ! subroutine calc_text_onscene_vertices(text,x0,r,siz,nvert,vert,centered)

contains

  !xx! scene

  !> Initialize a scene object associated with system isys, showing
  !> space (space_real or space_recip; if not given, the space the
  !> scene had).
  module subroutine scene_init(s,isys,space)
    use representations, only: reptype_unitcell, reptype_axes, repstyle_ballandstick,&
       repstyle_sticks, repflavor_unitcell_basic, repflavor_axes, repflavor_NUM, reptype_bz,&
       repflavor_bz, reptype_reclat, repflavor_reclat, reptype_recaxes, repflavor_recaxes,&
       reptype_skpoints, repflavor_skpoints
    use systems, only: sys, sysc, sys_ready, ok_system
    use global, only: crsmall
    use gui_main, only: lockbehavior
    class(scene), intent(inout), target :: s
    integer, intent(in) :: isys
    integer, intent(in), optional :: space

    ! check the system is sane (the space asked for is kept for a later init)
    if (present(space)) s%space = space
    if (.not.ok_system(isys,sys_ready)) return

    ! basic variables
    s%id = isys
    s%isinit = 1
    s%gen = s%gen + 1
    s%iscaminit = .false.
    if (allocated(s%campending)) deallocate(s%campending)
    if (allocated(s%rotpending)) deallocate(s%rotpending)
    call s%disp%init(isys)
    s%scenerad = 10d0
    s%scenecenter = 0d0
    s%scenexmin = 0d0
    s%scenexmax = 1d0
    s%resetrot = eye4
    s%resetext = 1d0
    s%forcebuildlists = .true.
    s%fieldgen_built = -1
    s%autoadded = .false.
    s%iqpt_selected = 0
    s%ifreq_selected = 0
    s%animation = 0
    s%anim_speed = anim_speed_default
    s%anim_amplitude = anim_amplitude_default

    ! appearance default settings
    call s%set_style_defaults()

    ! measure atom sets
    s%nmsel = 0
    s%msel = 0

    ! initialize representations (the editors of the old ones find
    ! them gone the next time they look them up: their uids are not here)
    if (allocated(s%rep)) deallocate(s%rep)
    allocate(s%rep(20))
    s%nrep = 0
    if (allocated(s%icount)) deallocate(s%icount)
    allocate(s%icount(0:repflavor_NUM))
    s%icount = 0
    if (allocated(s%iord)) deallocate(s%iord)
    allocate(s%iord(20))
    s%iord = 0

    ! transient representations (none on init)
    if (allocated(s%reptrans)) deallocate(s%reptrans)
    s%nreptrans = 0
    if (allocated(s%mshtrans)) deallocate(s%mshtrans)
    s%nmshtrans = 0
    s%vibarrow_owner = 0

    if (s%space == space_recip) then
       ! reciprocal space: the Brillouin zone, the reciprocal lattice
       ! points around it, the special k-points, and the reciprocal axes
       call s%add_representation(reptype_bz,repflavor_bz)
       call s%add_representation(reptype_reclat,repflavor_reclat)
       call s%add_representation(reptype_skpoints,repflavor_skpoints)
       call s%add_representation(reptype_recaxes,repflavor_recaxes)
    else
       ! atoms and bonds: the default look, with the bonds alone in a system
       ! too large for the atoms to be legible
       if (sys(isys)%c%ncel <= crsmall) then
          call s%set_style(repstyle_ballandstick)
       else
          call s%set_style(repstyle_sticks)
       end if

       ! unit cell
       if (.not.sys(isys)%c%ismolecule) &
          call s%add_representation(reptype_unitcell,repflavor_unitcell_basic)

       ! cartesian axes (shown by default for molecules)
       if (sys(isys)%c%ismolecule) &
          call s%add_representation(reptype_axes,repflavor_axes)
    end if

    ! reset the camera later
    s%camresetdist = 1.5_c_float
    s%camratio = 1.5_c_float

    ! sort the representations next pass
    s%forcesort = .true.
    s%timelastrender = 0d0
    s%timelastbuild = 0d0
    s%timelastcamchange = 0d0

    ! locking group for the camera
    s%forceresetcam = .true.
    if (lockbehavior == 0 .or. s%space == space_recip) then ! no-lock (a reciprocal-space scene is never locked)
       s%lockedcam = 0
    elseif (lockbehavior == 2) then ! all-lock
       s%lockedcam = -1
    else ! ==1, only scf
       if (sysc(isys)%collapse < 0) then
          s%lockedcam = sysc(isys)%uid
       elseif (sysc(isys)%collapse > 0) then
          s%lockedcam = sysc(sysc(isys)%collapse)%uid
       else
          s%lockedcam = 0
       end if
    end if

  end subroutine scene_init

  !> Terminate a scene object
  module subroutine scene_end(s)
    class(scene), intent(inout), target :: s

    s%isinit = 0
    s%iscaminit = .false.
    s%id = 0
    if (allocated(s%campending)) deallocate(s%campending)
    if (allocated(s%rotpending)) deallocate(s%rotpending)
    call s%gl%end()
    call s%obj%end()
    call s%disp%end()
    if (allocated(s%rep)) deallocate(s%rep)
    if (allocated(s%icount)) deallocate(s%icount)
    if (allocated(s%iord)) deallocate(s%iord)
    if (allocated(s%reptrans)) deallocate(s%reptrans)
    s%nreptrans = 0
    if (allocated(s%mshtrans)) deallocate(s%mshtrans)
    s%nmshtrans = 0
    s%nrep = 0
    s%iqpt_selected = 0
    s%ifreq_selected = 0
    s%animation = 0
    s%anim_speed = anim_speed_default
    s%anim_amplitude = anim_amplitude_default

  end subroutine scene_end

  !> Reset the camera position and direction. Sets scenerad,
  !> scenecenter, ortho_fov, persp_fov, v_center, v_up, v_pos, view,
  !> world, projection, and znear.
  module subroutine scene_reset(s)
    use utils, only: translate
    use param, only: pi
    use interfaces_glfw, only: glfwGetTime
    class(scene), intent(inout), target :: s

    real(c_float) :: pic
    real*8 :: hside

    ! default transformation matrices
    pic = real(pi,c_float)
    s%ortho_fov = 45._c_float
    s%persp_fov = 45._c_float

    ! apply the reset rotation about the scene center
    s%world = eye4
    call translate(s%world,s%scenecenter)
    s%world = matmul(s%world,s%resetrot)
    call translate(s%world,-s%scenecenter)

    ! camera distance and view matrix
    hside = reset_zoom_hside(s)
    s%campos = s%scenecenter
    s%campos(3) = s%campos(3) + real(hside,c_float) / tan(0.5_c_float * s%ortho_fov * pic / 180._c_float)
    s%camfront = (/zero,zero,-one/)
    s%camup = (/zero,one,zero/)
    call s%update_view_matrix()

    ! projection matrix
    call s%update_projection_matrix()

    ! the camera has been updated
    s%timelastcamchange = glfwGetTime()
    s%forceresetcam = .false.
    s%iscaminit = .true.

  end subroutine scene_reset

  !> Reset animation parameters in the scene
  module subroutine scene_reset_animation(s)
    class(scene), intent(inout), target :: s

    s%animation = 0
    s%anim_speed = anim_speed_default
    s%anim_amplitude = anim_amplitude_default

  end subroutine scene_reset_animation

  !> Amplitude of the displacements of the selected vibrational mode, as
  !> animated in the view: the user amplitude scaled so that low-frequency
  !> modes move more, as a thermal displacement would. Requires a valid
  !> mode selection.
  module function scene_vib_amplitude(s) result(fac)
    use systems, only: sys
    class(scene), intent(in) :: s
    real*8 :: fac

    real*8, parameter :: freq_ref = 300d0
    real*8, parameter :: freq_min = 50d0

    fac = s%anim_amplitude * sqrt(freq_ref / max(abs(sys(s%id)%c%vib%freq(s%ifreq_selected,s%iqpt_selected)),freq_min))

  end function scene_vib_amplitude

  !> Clear the selected vibrational mode and stop the animation.
  module subroutine scene_clear_vib_mode(s)
    class(scene), intent(inout) :: s

    s%iqpt_selected = 0
    s%ifreq_selected = 0
    s%animation = 0

  end subroutine scene_clear_vib_mode

  !> Reset atom colors in the scene to the defaults
  module subroutine scene_reset_atom_colors(s)
    use representations, only: reptype_cps, reptype_gpaths, reptype_guest
    use gui_main, only: ColorCP, ColorGpath
    class(scene), intent(inout), target :: s

    integer :: irep

    if (.not.allocated(s%rep)) return

    do irep = 1, s%nrep
       ! (a guest object whose system is gone has styles for another system)
       if (s%rep(irep)%type == reptype_guest .and. .not.s%rep(irep)%guest_ok()) cycle
       call s%rep(irep)%atoms%style%reset_colors(s%rep(irep))
       if (s%rep(irep)%type == reptype_cps) s%rep(irep)%cps%rgb = ColorCP
       if (s%rep(irep)%type == reptype_gpaths) then
          s%rep(irep)%gpaths%rgb = ColorGpath
          call s%rep(irep)%gpaths%apply_style(.true.,.false.)
       end if
    end do
    s%forcebuildlists = .true.

  end subroutine scene_reset_atom_colors

  !> Build the draw lists for the current scene. If nopreviews, leave
  !> out the transient previews (the markers and regions the tool
  !> windows show as an aid), for an export: the lists are then left
  !> flagged for a rebuild, so the next render has the previews again.
  module subroutine scene_build_lists(s,nopreviews)
    use representations, only: reptype_atoms, reptype_polyhedra, reptype_axes, reptype_symelem,&
       reptype_shapes, reptype_legend, reptype_colorbar, axes_winfrac_def, axplace_window, colorbar_rep,&
       reptype_recaxes, reptype_kpath, reptype_unitcell, reptype_guest
    use shapes, only: dl_append
    use interfaces_glfw, only: glfwGetTime
    use utils, only: translate
    use systems, only: sys, sys_ready, ok_system, sysc, cp_anchor_resolve
    use tools_math, only: eigsym, cross
    class(scene), intent(inout), target :: s
    logical, intent(in), optional :: nopreviews

    logical :: hide, skipped
    integer :: i, j, isph, nsel, nsph, k, ier, ifld, icel, loff(3)
    integer :: atomcells(3), iatrep
    real(c_float), allocatable :: rfit0(:) ! unshrunk radii of the spheres (apply_radcaps)
    real(c_float) :: xmin(3), xmax(3), maxrad, xc(3), deltacam(3)
    real*8 :: xcm(3), cov(3,3), xd(3), eval(3), ax(3,3), proj(3), rmin(3), rmax(3)
    type(scene_objects) :: objcut ! the unit cell objects as they are without the whole-cell request

    ! only build lists if system is initialized
    if (.not.ok_system(s%id,sys_ready)) return

    ! show the critical points the first time the system has them
    if (s%space == space_real) call s%add_cps_maybe()

    ! reset the draw lists
    call s%obj%reset()
    call objcut%reset()

    ! update the display
    call s%disp%update(s%id)

    ! regenerate the vibration arrows (they depend on the display and on
    ! everything else that forces a build)
    if (s%space == space_real) call vibarrow_refresh(s)

    ! how many cells already have their atoms drawn, and the first shown
    ! atoms object (the legends take the atom colors from it)
    atomcells = 0
    iatrep = 0
    do i = 1, s%nrep
       if (.not.s%rep(i)%isinit .or. .not.s%rep(i)%shown) cycle
       if (s%rep(i)%type /= reptype_atoms) cycle
       atomcells = max(atomcells,s%disp%ncells(s%rep(i)%disp))
       if (iatrep == 0) iatrep = i
    end do

    ! add the items by representation; defer reps that need the scene
    ! radius, and the 3D shapes and k-paths, which look up the drawn
    ! spheres (an arrow end on an atom or a k-point goes to its surface).
    do i = 1, s%nrep
       ! update to reflect changes in the number of atoms or molecules
       call s%rep(i)%update()

       ! add draw elements
       if ((s%rep(i)%type == reptype_axes .or. s%rep(i)%type == reptype_recaxes) .and.&
          s%rep(i)%axes%placement == axplace_window) cycle
       if (s%rep(i)%type == reptype_symelem) cycle
       if (s%rep(i)%type == reptype_shapes .or. s%rep(i)%type == reptype_kpath) cycle
       if (s%rep(i)%type == reptype_legend) cycle
       if (s%rep(i)%type == reptype_colorbar) cycle
       ! a guest system: built with its own Display, then placed in this scene
       if (s%rep(i)%type == reptype_guest) then
          call s%rep(i)%add_guest_elements(s%id,s%disp,s%obj)
          cycle
       end if
       ! with the whole cell asked for (show_full_cell), the unit cell
       ! objects are drawn after the size of the scene is known, and only
       ! the cell they draw otherwise counts for it: the center of the
       ! view and its size do not depend on the request
       if (s%fullcell .and. s%rep(i)%type == reptype_unitcell) then
          call s%rep(i)%add_draw_elements(s%disp,objcut,s%animation>0,s%iqpt_selected,s%ifreq_selected)
          cycle
       end if
       call s%rep(i)%add_draw_elements(s%disp,s%obj,s%animation>0,s%iqpt_selected,s%ifreq_selected,&
          noghost=all(atomcells >= s%disp%ncells(s%rep(i)%disp)))
    end do

    ! the legends, after the atoms objects have updated their styles
    do i = 1, s%nrep
       if (s%rep(i)%type /= reptype_legend) cycle
       if (iatrep > 0) then
          call s%rep(i)%add_draw_elements(s%disp,s%obj,s%animation>0,s%iqpt_selected,s%ifreq_selected,&
             ratoms=s%rep(iatrep))
       else
          call s%rep(i)%add_draw_elements(s%disp,s%obj,s%animation>0,s%iqpt_selected,s%ifreq_selected)
       end if
    end do

    ! the color bars, after the objects they show have their colors
    ! (the meshes of the isosurfaces and of the basin surfaces, the
    ! atoms colored by a property)
    do i = 1, s%nrep
       if (s%rep(i)%type /= reptype_colorbar) cycle
       k = colorbar_rep(s%rep(i)%colorbar,s%rep,s%nrep)
       if (k > 0) call s%rep(i)%add_draw_elements(s%disp,s%obj,s%animation>0,s%iqpt_selected,&
          s%ifreq_selected,riso=s%rep(k))
    end do

    ! the atoms at the centers of the coordination polyhedra are drawn
    ! inside them (before the shapes: their arrows end at the atoms)
    call apply_radcaps()

    ! the 3D shapes and the k-paths, after the spheres their arrows end on
    do i = 1, s%nrep
       if (s%rep(i)%type /= reptype_shapes .and. s%rep(i)%type /= reptype_kpath) cycle
       call s%rep(i)%add_draw_elements(s%disp,s%obj,s%animation>0,s%iqpt_selected,s%ifreq_selected,&
          noghost=all(atomcells >= s%disp%ncells(s%rep(i)%disp)))
    end do

    ! Keep the measure selection across rebuilds. msel(1:4) is the
    ! anchor identity (cell atom, or critical point with msel(1) < 0, +
    ! lattice vector); msel(5) is the sphere index. Clear it if the
    ! geometry changed after the selection was made (stale atom ids);
    ! a critical point is found again by content, and dropped if it is
    ! no longer drawn.
    if (s%nmsel > 0) then
       if (sysc(s%id)%timelastchange_geometry > s%timelastselect) then
          s%nmsel = 0
          s%msel = 0
       else
          nsel = 0
          do j = 1, s%nmsel
             isph = 0
             if (s%msel(1,j) > 0) then
                do i = 1, s%obj%nsph
                   if (all(s%obj%sph(i)%idx == s%msel(1:4,j))) then
                      isph = i
                      exit
                   end if
                end do
             elseif (cp_anchor_resolve(s%id,s%msel(1,j),ifld,icel,loff)) then
                do i = 1, s%obj%nsph
                   if (s%obj%sph(i)%cpidx(1) == icel .and. s%obj%sph(i)%cpidx(5) == ifld .and.&
                      all(s%obj%sph(i)%cpidx(2:4) == s%msel(2:4,j) + loff)) then
                      isph = i
                      exit
                   end if
                end do
             end if
             if (isph > 0) then
                nsel = nsel + 1
                s%msel(1:4,nsel) = s%msel(1:4,j)
                s%msel(5,nsel) = isph
             end if
          end do
          s%nmsel = nsel
       end if
    end if

    ! recalculate scene radius
    maxrad = 0._c_float
    do i = 1, s%nrep
       if (s%rep(i)%shown .and. (s%rep(i)%type == reptype_atoms .or.&
          (s%rep(i)%type == reptype_polyhedra .and. s%rep(i)%poly%showcorners))) then
          if (s%rep(i)%atoms%style%ntype > 0) then
             maxrad = max(maxrad,real(maxval(s%rep(i)%atoms%style%rad(1:s%rep(i)%atoms%style%ntype)),c_float))
          end if
       end if
    end do

    ! recalculate scene bounding box (ignore ghosts)
    nsph = count(.not.s%obj%sph(1:s%obj%nsph)%ghost)
    if (nsph + s%obj%ncyl + s%obj%ncylflat + s%obj%ncone + s%obj%nstring + objcut%ncylflat > 0) then
       do i = 1, 3
          xmin(i) = huge(1._c_float)
          xmax(i) = -huge(1._c_float)

          ! exclude ghost (pick-only) spheres so they do not affect framing
          xmin(i) = minval(s%obj%sph(1:s%obj%nsph)%x(i),mask=.not.s%obj%sph(1:s%obj%nsph)%ghost) - maxrad
          xmin(i) = min(xmin(i),minval(s%obj%cyl(1:s%obj%ncyl)%x1(i)))
          xmin(i) = min(xmin(i),minval(s%obj%cyl(1:s%obj%ncyl)%x2(i)))
          xmin(i) = min(xmin(i),minval(s%obj%cylflat(1:s%obj%ncylflat)%x1(i)))
          xmin(i) = min(xmin(i),minval(s%obj%cylflat(1:s%obj%ncylflat)%x2(i)))
          xmin(i) = min(xmin(i),minval(s%obj%cone(1:s%obj%ncone)%x1(i)))
          xmin(i) = min(xmin(i),minval(s%obj%cone(1:s%obj%ncone)%x2(i)))
          xmin(i) = min(xmin(i),minval(s%obj%string(1:s%obj%nstring)%x(i)))
          if (objcut%ncylflat > 0) then
             xmin(i) = min(xmin(i),minval(objcut%cylflat(1:objcut%ncylflat)%x1(i)))
             xmin(i) = min(xmin(i),minval(objcut%cylflat(1:objcut%ncylflat)%x2(i)))
          end if

          xmax(i) = maxval(s%obj%sph(1:s%obj%nsph)%x(i),mask=.not.s%obj%sph(1:s%obj%nsph)%ghost) + maxrad
          xmax(i) = max(xmax(i),maxval(s%obj%cyl(1:s%obj%ncyl)%x1(i)))
          xmax(i) = max(xmax(i),maxval(s%obj%cyl(1:s%obj%ncyl)%x2(i)))
          xmax(i) = max(xmax(i),maxval(s%obj%cylflat(1:s%obj%ncylflat)%x1(i)))
          xmax(i) = max(xmax(i),maxval(s%obj%cylflat(1:s%obj%ncylflat)%x2(i)))
          xmax(i) = max(xmax(i),maxval(s%obj%cone(1:s%obj%ncone)%x1(i)))
          xmax(i) = max(xmax(i),maxval(s%obj%cone(1:s%obj%ncone)%x2(i)))
          xmax(i) = max(xmax(i),maxval(s%obj%string(1:s%obj%nstring)%x(i)))
          if (objcut%ncylflat > 0) then
             xmax(i) = max(xmax(i),maxval(objcut%cylflat(1:objcut%ncylflat)%x1(i)))
             xmax(i) = max(xmax(i),maxval(objcut%cylflat(1:objcut%ncylflat)%x2(i)))
          end if
       end do
    else
       xmin = 0._c_float
       xmax = 1._c_float
    end if

    ! save the new scene center and center shift
    xc = s%scenecenter
    s%scenecenter = 0.5_c_float * (xmin + xmax)
    xc = s%scenecenter - xc

    ! save scene radius and bounding box
    s%scenerad = 0.5_c_float * norm2(xmax - xmin)
    s%scenexmin = xmin
    s%scenexmax = xmax

    ! reset-frame orientation and extents: small molecules are oriented along the principal axes
    ! (largest extent on screen x, then y, smallest along the view direction)
    s%resetrot = eye4
    s%resetext = xmax - xmin
    if (sys(s%id)%c%ismolecule .and. nsph >= 2 .and. nsph <= 100) then
       ! covariance matrix of the non-ghost sphere centers
       xcm = 0d0
       do i = 1, s%obj%nsph
          if (s%obj%sph(i)%ghost) cycle
          xcm = xcm + real(s%obj%sph(i)%x,8)
       end do
       xcm = xcm / nsph
       cov = 0d0
       do i = 1, s%obj%nsph
          if (s%obj%sph(i)%ghost) cycle
          xd = real(s%obj%sph(i)%x,8) - xcm
          do j = 1, 3
             cov(:,j) = cov(:,j) + xd * xd(j)
          end do
       end do

       ! keep the default orientation if the diagonalization fails
       ! (e.g. non-finite coordinates)
       call eigsym(cov,3,eval,ier)
       if (ier == 0) then

          ! axes: largest eigenvalue on screen x, second on y. Fix the signs
          ! deterministically (largest-magnitude component positive, so
          ! rebuilds do not flip the view) and make the frame right-handed.
          ax(:,1) = cov(:,3)
          ax(:,2) = cov(:,2)
          do j = 1, 2
             ax(:,j) = ax(:,j) / norm2(ax(:,j))
             k = maxloc(abs(ax(:,j)),1)
             if (ax(k,j) < 0d0) ax(:,j) = -ax(:,j)
          end do
          ax(:,3) = cross(ax(:,1),ax(:,2))
          s%resetrot(1:3,1:3) = real(transpose(ax),c_float)

          ! extents in the rotated frame: spheres with their radii, plus
          ! the endpoints of the other scene objects (as in the bounding box)
          rmin = huge(1d0)
          rmax = -huge(1d0)
          do i = 1, s%obj%nsph
             if (s%obj%sph(i)%ghost) cycle
             proj = matmul(real(s%obj%sph(i)%x,8),ax)
             rmin = min(rmin,proj - s%obj%sph(i)%r)
             rmax = max(rmax,proj + s%obj%sph(i)%r)
          end do
          do i = 1, s%obj%ncyl
             rmin = min(rmin,matmul(real(s%obj%cyl(i)%x1,8),ax))
             rmax = max(rmax,matmul(real(s%obj%cyl(i)%x1,8),ax))
             rmin = min(rmin,matmul(real(s%obj%cyl(i)%x2,8),ax))
             rmax = max(rmax,matmul(real(s%obj%cyl(i)%x2,8),ax))
          end do
          do i = 1, s%obj%ncylflat
             rmin = min(rmin,matmul(real(s%obj%cylflat(i)%x1,8),ax))
             rmax = max(rmax,matmul(real(s%obj%cylflat(i)%x1,8),ax))
             rmin = min(rmin,matmul(real(s%obj%cylflat(i)%x2,8),ax))
             rmax = max(rmax,matmul(real(s%obj%cylflat(i)%x2,8),ax))
          end do
          do i = 1, s%obj%ncone
             rmin = min(rmin,matmul(real(s%obj%cone(i)%x1,8),ax))
             rmax = max(rmax,matmul(real(s%obj%cone(i)%x1,8),ax))
             rmin = min(rmin,matmul(real(s%obj%cone(i)%x2,8),ax))
             rmax = max(rmax,matmul(real(s%obj%cone(i)%x2,8),ax))
          end do
          do i = 1, s%obj%nstring
             rmin = min(rmin,matmul(real(s%obj%string(i)%x,8),ax))
             rmax = max(rmax,matmul(real(s%obj%string(i)%x,8),ax))
          end do
          s%resetext = real(rmax - rmin,c_float)
       end if
    end if

    ! translate the scene so the center position remains unchanged. Under
    ! fixcam, compensate instead the shift of the content the caller gave
    ! (a new cell origin) or, in a molecule, the shift of the molecular
    ! cell origin, so a re-fit of the encompassing cell does not move the
    ! scene content. Not if the system was a crystal at the last build:
    ! a crystal made from the molecule has the same cell, so the content
    ! does not move.
    if (s%iscaminit) then
       if (.not.s%nextbuildlists_fixcam) then
          call translate(s%world,-xc)
       elseif (sys(s%id)%c%ismolecule) then
          if (s%buildismol) then
             deltacam = real(sys(s%id)%c%molx0 - s%buildmolx0,c_float)
             if (any(abs(deltacam) > 0._c_float)) call translate(s%world,deltacam)
          end if
       elseif (any(abs(s%nextbuildlists_shift) > 0d0)) then
          call translate(s%world,real(s%nextbuildlists_shift,c_float))
       end if
    end if
    s%nextbuildlists_fixcam = .false.
    s%nextbuildlists_shift = 0d0
    s%buildmolx0 = sys(s%id)%c%molx0
    s%buildismol = sys(s%id)%c%ismolecule

    ! a system that had no atoms has nothing to frame, so the camera is
    ! meaningless until the first atoms appear: reset it when they do
    if (s%buildncel == 0 .and. sys(s%id)%c%ncel > 0) s%forceresetcam = .true.
    s%buildncel = sys(s%id)%c%ncel

    ! build the window-anchored axes
    do i = 1, s%nrep
       if ((s%rep(i)%type == reptype_axes .or. s%rep(i)%type == reptype_recaxes) .and.&
          s%rep(i)%axes%placement == axplace_window) then
          if (s%rep(i)%axes%scale_auto .and. sys(s%id)%c%ncel > 0) then
             s%rep(i)%axes%scale = axes_winfrac_def * real(s%scenerad,8) / max(s%rep(i)%axes%length,1d-10)
             s%rep(i)%axes%scale_auto = .false.
          end if
          call s%rep(i)%add_draw_elements(s%disp,s%obj,s%animation>0,s%iqpt_selected,s%ifreq_selected)
       end if
    end do

    ! persistent symmetry-elements
    do i = 1, s%nrep
       if (s%rep(i)%type == reptype_symelem) then
          s%rep(i)%symelem%size = real(s%scenerad,8)
          s%rep(i)%symelem%cen = real(s%scenecenter,8)
          call s%rep(i)%add_draw_elements(s%disp,s%obj,s%animation>0,s%iqpt_selected,s%ifreq_selected)
       end if
    end do

    ! the unit cell objects, whole in the vacuum directions (see above)
    if (s%fullcell) then
       do i = 1, s%nrep
          if (s%rep(i)%type /= reptype_unitcell) cycle
          call s%rep(i)%add_draw_elements(s%disp,s%obj,s%animation>0,s%iqpt_selected,s%ifreq_selected,&
             fullcell=.true.)
       end do
    end if

    ! Transient representations: built last so they do not perturb the camera or scene size.
    hide = .false.
    if (present(nopreviews)) hide = nopreviews
    skipped = .false.
    do i = 1, s%nreptrans
       if (.not.s%reptrans(i)%isinit) cycle
       if (hide .and. s%reptrans(i)%preview) then
          skipped = .true.
          cycle
       end if
       call s%reptrans(i)%update()
       if (s%reptrans(i)%type == reptype_symelem) then
          s%reptrans(i)%symelem%size = real(s%scenerad,8)
          s%reptrans(i)%symelem%cen = real(s%scenecenter,8)
       end if
       if (s%reptrans(i)%type == reptype_guest) then
          call s%reptrans(i)%add_guest_elements(s%id,s%disp,s%obj)
          cycle
       end if
       call s%reptrans(i)%add_draw_elements(s%disp,s%obj,s%animation>0,s%iqpt_selected,s%ifreq_selected)
    end do
    if (s%nreptrans > 0) call apply_radcaps()

    ! Transient meshes: the same.
    do i = 1, s%nmshtrans
       call dl_append(s%obj%msh,s%obj%nmsh,s%mshtrans(i)%mesh)
    end do

    ! flag whether any object is anchored to the window borders (the view
    ! window uses this to re-render when the window geometry changes)
    s%hasanchoredobj = (s%obj%ncylover > 0 .or. s%obj%nconeover > 0 .or. s%obj%nstringover > 0 .or.&
       s%obj%nlegend > 0 .or. s%obj%nscalebar > 0 .or. s%obj%ncolorbar > 0)

    ! rebuilding lists is done (lists without the previews are rebuilt
    ! for the next render); the cached instance buffers are now stale and
    ! must be repacked/uploaded on the next render
    s%forcebuildlists = skipped
    s%gl%inst_valid = .false.
    s%isinit = 2
    s%timelastbuild = glfwGetTime()
    s%nbuild = s%nbuild + 1
    s%fieldgen_built = sys(s%id)%fieldgen

  contains

    !> Shrink the fitpoly spheres so that each fits inside the
    !> coordination polyhedron centered on its atom image (the radius
    !> caps), but not below a fraction of their own radius. The caps
    !> are hashed by atom image for the lookup. The unshrunk radii are
    !> kept in rfit0, so a second call (after the transient objects)
    !> applies the floor to the original radius, not a shrunk one.
    subroutine apply_radcaps()
      use representations, only: poly_centerfit_min
      integer :: j, k, ih, n0
      integer, allocatable :: head(:), next(:)
      real(c_float) :: rcap, r0
      real(c_float), allocatable :: raux(:)

      if (s%obj%ncap == 0) return

      ! remember the unshrunk radii of the spheres added since the last call
      n0 = 0
      if (allocated(rfit0)) n0 = size(rfit0,1)
      if (n0 < s%obj%nsph) then
         allocate(raux(s%obj%nsph))
         if (n0 > 0) raux(1:n0) = rfit0
         raux(n0+1:s%obj%nsph) = s%obj%sph(n0+1:s%obj%nsph)%r
         call move_alloc(raux,rfit0)
      end if

      ! chain the caps by the hash of their atom image
      allocate(head(s%obj%ncap),next(s%obj%ncap))
      head = 0
      do k = 1, s%obj%ncap
         ih = capkey(s%obj%cap(k)%idx,s%obj%ncap)
         next(k) = head(ih)
         head(ih) = k
      end do

      do j = 1, s%obj%nsph
         if (.not.s%obj%sph(j)%fitpoly) cycle
         rcap = huge(1._c_float)
         k = head(capkey(s%obj%sph(j)%idx,s%obj%ncap))
         do while (k > 0)
            if (all(s%obj%cap(k)%idx == s%obj%sph(j)%idx)) rcap = min(rcap,s%obj%cap(k)%r)
            k = next(k)
         end do
         r0 = rfit0(j)
         if (rcap < r0) s%obj%sph(j)%r = max(rcap,real(poly_centerfit_min,c_float) * r0)
      end do

    end subroutine apply_radcaps

    !> Bucket (1 to nb) of the atom image idx (cell atom + lattice vector).
    function capkey(idx,nb) result(ih)
      integer(c_int), intent(in) :: idx(4)
      integer, intent(in) :: nb
      integer :: ih

      ih = int(modulo(73856093_8 * idx(1) + 19349663_8 * idx(2) + 83492791_8 * idx(3) + &
         idx(4),int(nb,8))) + 1

    end function capkey

  end subroutine scene_build_lists

  !> Draw the scene. If nopreviews, leave out the transient previews
  !> (the markers and regions of the tool windows), for an exported
  !> image; the next render has them again.
  module subroutine scene_render(s,nopreviews)
    use interfaces_glfw, only: glfwGetTime
    use interfaces_cimgui
    use interfaces_opengl3
    use shapes, only: textVAOos, textVBOos, quadnel, trinel,&
       sph_inst_nf, cyl_inst_nf, mesh_inst_nf, text_vert_nf, connel, nmaxcone,&
       glb_cone, glb_plane, glb_tri, glb_conescr, ensure_pack
    use gui_main, only: fonts, fontbakesize_large, font_large, uiscale
    use systems, only: sys, sysc
    use tools_io, only: string
    use shaders, only: shader_text_onscene, shader_sphere, shader_cylinder,&
       shader_mesh, shader_iso, shader_flat, useshader, setuniform_int, setuniform_float, setuniform_vec3,&
       setuniform_mat4,&
       uniloc, u_world, u_view, u_projection, u_isortho, u_displ, u_upick,&
       u_isanchored, u_anchored_ndc, u_anchored_scale, u_textcolor
    use param, only: img, pi
    class(scene), intent(inout), target :: s
    logical, intent(in), optional :: nopreviews

    real(c_float) :: xsel(3,4), radsel(4), vw(4,4), vw3(3)
    complex(c_float_complex) :: displ
    real*8 :: deltat, fac, time
    logical :: doit, dobuild

    real(c_float), parameter :: msel_thickness = 0.1_c_float
    real(c_float), parameter :: sel_thickness = 0.2_c_float
    real(c_float), parameter :: sel_label_size = 1.2_c_float

    ! check that the scene and system are initialized
    if (s%isinit == 0) return

    ! drop the vibration animation if the vibration data is gone
    if (s%ifreq_selected > 0 .or. s%iqpt_selected > 0) then
       doit = .not.sys(s%id)%c%vib%hasvibs
       if (.not.doit) doit = s%iqpt_selected > sys(s%id)%c%vib%nqpt .or.&
          s%ifreq_selected > sys(s%id)%c%vib%nfreq
       if (doit) then
          s%iqpt_selected = 0
          s%ifreq_selected = 0
          s%animation = 0
       end if
    end if

    ! buffers, draw lists, camera lock, camera reset
    call scene_render_prepare(s,nopreviews)

    ! view*world for this frame (fixed for the rest of the render)
    vw = matmul(s%view,s%world)

    ! get the time
    time = glfwGetTime()

    ! render text with the large font
    call igPushFont(font_large)

    ! calculate the time factor for the animation
    displ = 0._c_float
    if (s%ifreq_selected > 0 .and. s%iqpt_selected > 0 .and. s%animation > 0) then
       fac = s%vib_amplitude()
       if (s%animation == 1) then
          ! manual
          displ = cmplx(fac * exp(0.5d0 * s%anim_phase * pi * img),kind=c_float_complex)
       else
          ! automatic
          deltat = time - s%timerefanimation
          displ = cmplx(fac * exp(deltat * s%anim_speed * img),kind=c_float_complex)
       end if
    end if

    ! decide whether this scene's cached instance buffers must be rebuilt and uploaded
    dobuild = .not.s%gl%inst_valid

    ! In all the passes that blend, the alpha of the render texture is
    ! accumulated apart from the color (glBlendFuncSeparate), so that
    ! it stays opaque over an opaque background: the texture is blended
    ! again over the window, which would darken the translucent
    ! objects, and an exported image would be see-through at them.

    ! draw the opaque spheres (the translucent ones, e.g. the transient
    ! shape markers, are drawn below, after the opaque objects)
    if (s%obj%nsph > 0) then
       call setup_shader(shader_sphere)
       call glEnable(GL_BLEND)
       call glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
       if (dobuild) then
          call draw_all_spheres()
       else
          call s%gl%redraw_spheres(s%gl%nsph_inst)
       end if
       call glDisable(GL_BLEND)
    elseif (dobuild) then
       ! no spheres: forget the instances of the last build (else the
       ! translucent ones, e.g. the markers of a closed tool window,
       ! would still be drawn below)
       s%gl%nsph_inst = 0
       s%gl%nsphtr_inst = 0
    end if

    ! draw the bonds and the unit-cell edges
    if (s%obj%ncyl + s%obj%ncylflat > 0) then
       call setup_shader(shader_cylinder)
       call glEnable(GL_BLEND)
       call glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
       if (dobuild) then
          call draw_all_cylinders()
       else
          call s%gl%redraw_cylinders(s%gl%ncyl_inst)
       end if
       call glDisable(GL_BLEND)
    end if

    ! upload the isosurface meshes and draw the opaque ones.  These
    ! write depth, so they go before the translucent passes below,
    ! which do not.
    if (s%obj%nmsh > 0) then
       call setup_shader(shader_iso)
       call glDisable(GL_CULL_FACE)
       if (dobuild) &
          call s%gl%upload_meshes(s%obj%nmsh,s%obj%msh)
       call s%gl%draw_meshes(.true.)
       call glEnable(GL_CULL_FACE)
    end if

    ! upload the planar shapes, and draw the ones that go behind the scene.
    ! Their depth is just short of the far plane, so they are tested against
    ! the opaque objects drawn so far and show only over the background; the
    ! translucent objects drawn below blend over them.
    if (s%obj%nflatback + s%obj%nflatfront > 0) then
       if (dobuild) &
          call s%gl%upload_flat(s%obj%nflatback,s%obj%flatback,s%obj%nflatfront,s%obj%flatfront)
       if (s%obj%nflatback > 0) call draw_planar(0,s%obj%nflatback)
    end if

    ! draw the plain meshes (cones, planes, polyhedra triangles)
    if (s%obj%ncone + s%obj%nplane + s%obj%ntriangle > 0) then
       call setup_shader(shader_mesh)

       ! cones (arrowheads)
       if (s%obj%ncone > 0) then
          if (dobuild) then
             call draw_all_cones()
          else
             call s%gl%redraw_mesh(glb_cone,connel(nmaxcone),s%gl%ncone_inst)
          end if
       end if

       ! flat rectangles and polyhedra triangles (translucent: keep the depth
       ! test but disable depth writes so atoms/labels behind stay visible)
       if (s%obj%nplane + s%obj%ntriangle > 0) then
          call glDisable(GL_CULL_FACE)
          call glEnable(GL_BLEND)
          call glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
          call glDepthMask(int(GL_FALSE,c_signed_char))
          if (s%obj%nplane > 0) then
             if (dobuild) then
                call draw_all_planes()
             else
                call s%gl%redraw_mesh(glb_plane,quadnel,s%gl%nplane_inst)
             end if
          end if
          if (s%obj%ntriangle > 0) then
             if (dobuild) then
                call draw_all_triangles()
             else
                call s%gl%redraw_mesh(glb_tri,trinel,s%gl%ntri_inst)
             end if
          end if
          call glDepthMask(int(GL_TRUE,c_signed_char))
          call glDisable(GL_BLEND)
          call glEnable(GL_CULL_FACE)
       end if
    end if

    ! draw the translucent isosurface meshes: keep the depth test but
    ! disable the depth writes, so objects behind them still show through.
    ! Blending is order-dependent, so their triangles are depth-sorted
    ! back to front for the current camera first
    if (s%obj%nmsh > 0) then
       vw3 = vw(3,1:3) ! contiguous copy of the depth row (a row section would make a temporary)
       call s%gl%sort_meshes(vw3)
       call setup_shader(shader_iso)
       call glDisable(GL_CULL_FACE)
       call glEnable(GL_BLEND)
       call glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
       call glDepthMask(int(GL_FALSE,c_signed_char))
       call s%gl%draw_meshes(.false.)
       call glDepthMask(int(GL_TRUE,c_signed_char))
       call glDisable(GL_BLEND)
       call glEnable(GL_CULL_FACE)
    end if

    ! translucent spheres: keep the depth test but disable the depth
    ! writes, so that the bonds and atoms behind them still show
    ! through.
    if (s%gl%nsphtr_inst > 0) then
       call setup_shader(shader_sphere)
       call glEnable(GL_BLEND)
       call glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
       call glDepthMask(int(GL_FALSE,c_signed_char))
       call s%gl%draw_spheres(s%gl%nsphtr_inst,s%gl%packsphtr,.true.)
       call glDepthMask(int(GL_TRUE,c_signed_char))
       call glDisable(GL_BLEND)
    end if

    ! this scene's cached instance buffers are now current
    s%gl%inst_valid = .true.

    ! draw the measure selection atoms
    if (s%nmsel > 0) then
       call setup_shader(shader_sphere)
       call glEnable(GL_BLEND)
       call glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
       call draw_all_mselections()
       call glDisable(GL_BLEND)
    end if

    ! render labels and selection labels with on-scene text
    ! text quads have reversed winding -> disable culling
    call setup_shader(shader_text_onscene)
    call glDisable(GL_MULTISAMPLE)
    call glEnable(GL_BLEND)
    call glBlendEquation(GL_FUNC_ADD)
    call glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
    call glActiveTexture(GL_TEXTURE0)
    call glBindTexture(GL_TEXTURE_2D, transfer(fonts%TexID,1_c_int))
    call glDisable(GL_CULL_FACE)
    call draw_all_text()
    if (s%nmsel > 0) &
       call draw_display_text()
    call glEnable(GL_CULL_FACE)
    call glEnable(GL_MULTISAMPLE)
    call glDisable(GL_BLEND)

    ! highlight the highlighted/selected atoms
    doit = .false.
    if (allocated(sysc(s%id)%highlight_rgba)) &
       doit = any(sysc(s%id)%highlight_rgba >= 0._c_float)
    if (.not.doit.and.allocated(sysc(s%id)%highlight_rgba_transient)) &
       doit = any(sysc(s%id)%highlight_rgba_transient >= 0._c_float)
    if (doit) then
       call setup_shader(shader_sphere)
       call glEnable(GL_BLEND)
       call glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
       call draw_highlights()
       call glDisable(GL_BLEND)
    end if

    ! window-anchored overlay objects (e.g. axes), drawn on top of the scene
    if (s%obj%ncylover + s%obj%nconeover + s%obj%nstringover > 0) &
       call render_overlay()

    ! planar shapes in front of everything, including the overlay
    if (s%obj%nflatfront > 0) then
       call glClear(GL_DEPTH_BUFFER_BIT)
       call draw_planar(s%obj%nflatback,s%obj%nflatfront)
    end if

    ! the legends, scale bars, and color bars, on top of everything
    if (s%obj%nlegend > 0) call render_legend()
    if (s%obj%nscalebar > 0) call render_scalebar()
    if (s%obj%ncolorbar > 0) call render_colorbar()

    ! pop the large font
    call igPopFont()

    ! clean up
    call glBindBuffer(GL_ARRAY_BUFFER, 0)
    call glBindVertexArray(0)
    call glBindTexture(GL_TEXTURE_2D, 0)

    ! save the rendering time
    s%timelastrender = time

  contains
    !> Bind shader ishader and set the shared scene uniforms
    subroutine setup_shader(ishader)
      integer, intent(in) :: ishader

      call useshader(ishader)
      call setuniform_mat4(s%world,idxi=uniloc(u_world))
      call setuniform_mat4(s%view,idxi=uniloc(u_view))
      call setuniform_mat4(s%projection,idxi=uniloc(u_projection))
      call setuniform_int(0_c_int,idxi=uniloc(u_isanchored))
      call setuniform_vec3((/real(displ,c_float),real(aimag(displ),c_float),0._c_float/),idxi=uniloc(u_displ))
      if (ishader == shader_sphere .or. ishader == shader_cylinder) &
         call setuniform_int(merge(1_c_int,0_c_int,s%isortho),idxi=uniloc(u_isortho))
      ! both impostor shaders double as pick shaders
      if (ishader == shader_sphere .or. ishader == shader_cylinder) &
         call setuniform_int(0_c_int,idxi=uniloc(u_upick))

    end subroutine setup_shader

    ! draw all spheres in the scene
    subroutine draw_all_spheres()
      integer :: i, n, ntr
      real(c_float), parameter :: zr(4) = 0._c_float

      ! translucent spheres are split off into their own list: they are drawn
      ! after the opaque geometry and with the depth writes off, so that what
      ! is behind them (bonds, atoms, labels) is not culled away. Count them
      ! first: most scenes have none, and the second list then costs nothing
      ntr = 0
      do i = 1, s%obj%nsph
         if (s%obj%sph(i)%ghost) cycle
         if (s%obj%sph(i)%alpha < 1._c_float) ntr = ntr + 1
      end do
      call ensure_pack(s%gl%packsph,sph_inst_nf,s%obj%nsph-ntr)
      if (ntr > 0) call ensure_pack(s%gl%packsphtr,sph_inst_nf,ntr)
      n = 0
      ntr = 0
      do i = 1, s%obj%nsph
         if (s%obj%sph(i)%ghost) cycle ! invisible pick-only target, not drawn
         if (s%obj%sph(i)%alpha < 1._c_float) then
            ntr = ntr + 1
            call sphere_pack(s%gl%packsphtr(:,ntr),s%obj%sph(i)%x,s%obj%sph(i)%r,&
               (/s%obj%sph(i)%rgb,s%obj%sph(i)%alpha/),s%obj%sph(i)%border,&
               s%obj%sph(i)%rgbborder,s%obj%sph(i)%xdelta,zr,s%obj%sph(i)%occ,&
               s%obj%sph(i)%occ_empty_rgb,s%obj%sph(i)%pie_cum,s%obj%sph(i)%pie_rgb,&
               s%obj%sph(i)%rim)
         else
            n = n + 1
            call sphere_pack(s%gl%packsph(:,n),s%obj%sph(i)%x,s%obj%sph(i)%r,&
               (/s%obj%sph(i)%rgb,s%obj%sph(i)%alpha/),s%obj%sph(i)%border,&
               s%obj%sph(i)%rgbborder,s%obj%sph(i)%xdelta,zr,s%obj%sph(i)%occ,&
               s%obj%sph(i)%occ_empty_rgb,s%obj%sph(i)%pie_cum,s%obj%sph(i)%pie_rgb)
         end if
      end do
      call s%gl%draw_spheres(n,s%gl%packsph,.false.)
      s%gl%nsph_inst = n
      s%gl%nsphtr_inst = ntr

    end subroutine draw_all_spheres

    !> Build and draw all cylinder impostors: bonds (multi-bonds
    !> expanded into laterally-offset instances; dashed and the
    !> aromatic interior expanded into short capped-cylinder dashes)
    !> and the unit-cell edges (plain, no border).
    subroutine draw_all_cylinders()
      integer :: i, n, k, j, nseg, ntot, ndash
      real(c_float) :: x1(3), x2(3), rgba(4), r, rgeo, bcol(3), bord, outw(3)
      real(c_float) :: dl(3), dir(3), blen, p, half, tc, sx1(3), sx2(3), t1, t2
      complex(c_float_complex) :: xd1(3), xd2(3), sd1(3), sd2(3)
      logical :: dsh(3)
      real(c_float), parameter :: zv(3) = 0._c_float

      ! count the instances (dashes expand into several short cylinders)
      ntot = s%obj%ncylflat
      do i = 1, s%obj%ncyl
         select case (s%obj%cyl(i)%order)
         case (-1)
            ntot = ntot + 1 + cyl_dash_count(s%obj%cyl(i))
         case (0)
            ntot = ntot + cyl_dash_count(s%obj%cyl(i))
         case (2)
            ntot = ntot + 2
         case (3)
            ntot = ntot + 3
         case default
            ntot = ntot + 1
         end select
      end do

      call ensure_pack(s%gl%packcyl,cyl_inst_nf,ntot)
      n = 0

      ! bonds: expand the bond order into one or more (possibly dashed) runs
      do i = 1, s%obj%ncyl
         x1 = s%obj%cyl(i)%x1
         x2 = s%obj%cyl(i)%x2
         xd1 = s%obj%cyl(i)%x1delta
         xd2 = s%obj%cyl(i)%x2delta
         r = s%obj%cyl(i)%r
         rgeo = 0.5_c_float * r
         rgba = (/s%obj%cyl(i)%rgb, s%obj%cyl(i)%alpha/)
         bord = s%obj%cyl(i)%border
         bcol = s%obj%cyl(i)%rgbborder
         outw = 0._c_float
         if (s%obj%cyl(i)%order == -1) outw = s%obj%cyl(i)%arvec
         call cyl_bond_runs(s%obj%cyl(i)%order,r,nseg,dl,dsh)

         blen = norm2(x2-x1)
         dir = 0._c_float
         if (blen > 1e-7_c_float) dir = (x2-x1)/blen

         do k = 1, nseg
            if (dsh(k)) then
               ! string of short capped cylinders (dashes); each dash carries
               ! the endpoint deltas interpolated at its fractional positions,
               ! so the dashes ride the animated bond
               ndash = cyl_dash_count(s%obj%cyl(i))
               p = blen / real(ndash,c_float)
               half = 0.25_c_float * p
               do j = 0, ndash-1
                  tc = (real(j,c_float) + 0.5_c_float) * p
                  sx1 = x1 + dir * (tc - half)
                  sx2 = x1 + dir * (tc + half)
                  t1 = (tc - half) / max(blen,1e-7_c_float)
                  t2 = (tc + half) / max(blen,1e-7_c_float)
                  sd1 = (1._c_float - t1) * xd1 + t1 * xd2
                  sd2 = (1._c_float - t2) * xd1 + t2 * xd2
                  n = n + 1
                  call cyl_pack(s%gl%packcyl(:,n),sx1,sx2,rgeo,rgba,bord,bcol,dl(k),outw,sd1,sd2)
               end do
            else
               n = n + 1
               call cyl_pack(s%gl%packcyl(:,n),x1,x2,rgeo,rgba,bord,bcol,dl(k),outw,xd1,xd2)
            end if
         end do
      end do

      ! unit-cell edges: plain cylinders, no border
      do i = 1, s%obj%ncylflat
         n = n + 1
         call cyl_pack(s%gl%packcyl(:,n),s%obj%cylflat(i)%x1,s%obj%cylflat(i)%x2,&
            0.5_c_float*s%obj%cylflat(i)%r,(/s%obj%cylflat(i)%rgb,1._c_float/),&
            0._c_float,zv,0._c_float,zv,s%obj%cylflat(i)%x1delta,s%obj%cylflat(i)%x2delta)
      end do

      call s%gl%draw_cylinders(n,s%gl%packcyl,.false.)
      s%gl%ncyl_inst = n

    end subroutine draw_all_cylinders

    subroutine draw_all_cones()
      integer :: i, n
      real(c_float) :: model(4,4)

      call ensure_pack(s%gl%packmesh,mesh_inst_nf,s%obj%ncone)
      n = 0
      do i = 1, s%obj%ncone
         if (norm2(s%obj%cone(i)%x2 - s%obj%cone(i)%x1) < 1e-4_c_float) cycle
         call cone_model(s%obj%cone(i)%x1,s%obj%cone(i)%x2,s%obj%cone(i)%r,model)
         n = n + 1
         call mesh_pack(s%gl%packmesh(:,n),model,(/s%obj%cone(i)%rgb,1._c_float/))
      end do
      call s%gl%draw_mesh(glb_cone,connel(nmaxcone),n,s%gl%packmesh)
      s%gl%ncone_inst = n

    end subroutine draw_all_cones

    !> Draw n uploaded planar-shape vertices starting at vertex first. Each
    !> shape has its own depth, written here, so a shape covers the ones
    !> before it and its overlapping triangles (stroke joins, the stroke over
    !> the fill) blend only once. The alpha channel is accumulated (not
    !> blended like the color), so a translucent shape does not make the
    !> render texture itself translucent.
    subroutine draw_planar(first,n)
      integer, intent(in) :: first, n

      call useshader(shader_flat)
      call glDisable(GL_CULL_FACE)
      call glEnable(GL_BLEND)
      call glBlendEquation(GL_FUNC_ADD)
      call glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
      call s%gl%draw_flat(first,n)
      call glDisable(GL_BLEND)
      call glEnable(GL_CULL_FACE)

    end subroutine draw_planar

    !> Target NDC position (overndc) and zoom-compensation factor (overf) for an
    !> overlay item at the window fraction winpos. The shader (isanchored) anchors the
    !> local-origin geometry at overndc and scales it by overf.
    subroutine overlay_ndc_scale(winpos,scalewithzoom,projover,overndc,overf)
      real(c_float), intent(in) :: winpos(2)
      logical, intent(in) :: scalewithzoom
      real(c_float), intent(in) :: projover(4,4)
      real(c_float), intent(out) :: overndc(3), overf

      call overlay_anchor(s,winpos,scalewithzoom,projover,overndc(1:2),overf)
      overndc(3) = 0._c_float

    end subroutine overlay_ndc_scale

    !> Render the window-anchored overlay objects (e.g. the axes gizmo). Each
    !> overlay item carries its own window position and zoom-scale flag; the object
    !> shaders (isanchored) anchor the local-origin geometry at the requested NDC
    !> position, drawn on top with an orthographic projection. Cylinders use the
    !> cylinder impostor, cones the mesh shader, and strings the on-scene text
    !> shader. Consecutive items with the same window placement (in practice, the
    !> shafts/heads of one axes gizmo) are batched into a single instanced draw.
    subroutine render_overlay()
      real(c_float) :: projover(4,4), overndc(3), overf
      real(c_float) :: model(4,4)
      integer :: i, j, k, n
      real(c_float), parameter :: zv(3) = 0._c_float
      complex(c_float_complex), parameter :: zc(3) = (0._c_float,0._c_float)

      ! the overlay pass always uses an orthographic projection, with a symmetric
      ! depth range so the anchored (eye-origin-centered) geometry is never clipped
      call ortho_projection(s,projover,symz=.true.)

      ! "behind" strings: drawn before the depth clear, so they are tested
      ! against the scene depth and show only where no scene object was drawn
      call render_overlay_strings(projover,.true.)

      ! clear the depth buffer so the overlay always draws on top
      call glClear(GL_DEPTH_BUFFER_BIT)

      ! shafts: cylinder impostors, anchored, batched by window placement
      if (s%obj%ncylover > 0) then
         call useshader(shader_cylinder)
         call setuniform_mat4(s%world,idxi=uniloc(u_world))
         call setuniform_mat4(s%view,idxi=uniloc(u_view))
         call setuniform_mat4(projover,idxi=uniloc(u_projection))
         call setuniform_int(1_c_int,idxi=uniloc(u_isortho))
         call setuniform_int(1_c_int,idxi=uniloc(u_isanchored))
         call ensure_pack(s%gl%packcyl,cyl_inst_nf,s%obj%ncylover)
         i = 1
         do while (i <= s%obj%ncylover)
            j = over_group_end(s%obj%cylover,s%obj%ncylover,i)
            call overlay_ndc_scale(s%obj%cylover(i)%winpos,s%obj%cylover(i)%scalewithzoom,projover,overndc,overf)
            call setuniform_vec3(overndc,idxi=uniloc(u_anchored_ndc))
            call setuniform_float(overf,idxi=uniloc(u_anchored_scale))
            n = 0
            do k = i, j
               n = n + 1
               call cyl_pack(s%gl%packcyl(:,n),s%obj%cylover(k)%x1,s%obj%cylover(k)%x2,&
                  0.5_c_float*s%obj%cylover(k)%r,(/s%obj%cylover(k)%rgb,1._c_float/),&
                  s%obj%cylover(k)%border,s%obj%cylover(k)%rgbborder,0._c_float,zv,zc,zc)
            end do
            call s%gl%draw_cylinders(n,s%gl%packcyl,.true.)
            i = j + 1
         end do
      end if

      ! arrowheads: cone meshes, anchored, batched by window placement
      if (s%obj%nconeover > 0) then
         call useshader(shader_mesh)
         call setuniform_mat4(s%world,idxi=uniloc(u_world))
         call setuniform_mat4(s%view,idxi=uniloc(u_view))
         call setuniform_mat4(projover,idxi=uniloc(u_projection))
         call setuniform_int(1_c_int,idxi=uniloc(u_isanchored))
         call ensure_pack(s%gl%packmesh,mesh_inst_nf,s%obj%nconeover)
         i = 1
         do while (i <= s%obj%nconeover)
            j = over_group_end(s%obj%coneover,s%obj%nconeover,i)
            call overlay_ndc_scale(s%obj%coneover(i)%winpos,s%obj%coneover(i)%scalewithzoom,projover,overndc,overf)
            call setuniform_vec3(overndc,idxi=uniloc(u_anchored_ndc))
            call setuniform_float(overf,idxi=uniloc(u_anchored_scale))
            n = 0
            do k = i, j
               if (norm2(s%obj%coneover(k)%x2 - s%obj%coneover(k)%x1) < 1e-4_c_float) cycle
               call cone_model(s%obj%coneover(k)%x1,s%obj%coneover(k)%x2,s%obj%coneover(k)%r,model)
               n = n + 1
               call mesh_pack(s%gl%packmesh(:,n),model,(/s%obj%coneover(k)%rgb,1._c_float/))
            end do
            call s%gl%draw_mesh(glb_conescr,connel(nmaxcone),n,s%gl%packmesh)
            i = j + 1
         end do
      end if

      ! labels: streamed per string (each carries its own color and placement)
      call render_overlay_strings(projover,.false.)

    end subroutine render_overlay

    !> Draw the overlay strings, streamed per string (each carries its own
    !> color and placement). If dobehind, draw the strings with depth (before
    !> the overlay depth clear, tested against the scene depth buffer);
    !> otherwise draw the depth-less strings (on top of everything).
    subroutine render_overlay_strings(projover,dobehind)
      real(c_float), intent(in) :: projover(4,4)
      logical, intent(in) :: dobehind

      integer :: i
      integer(c_int) :: nvert
      real(c_float) :: overndc(3), overf, hside, siz
      real(c_float), allocatable, target :: vert(:,:)

      if (s%obj%nstringover <= 0) return
      if (.not.any(s%obj%stringover(1:s%obj%nstringover)%depth .eqv. dobehind)) return

      call useshader(shader_text_onscene)
      call setuniform_int(1_c_int,idxi=uniloc(u_isanchored))
      call setuniform_mat4(s%world,idxi=uniloc(u_world))
      call setuniform_mat4(s%view,idxi=uniloc(u_view))
      call setuniform_mat4(projover,idxi=uniloc(u_projection))
      call glDisable(GL_MULTISAMPLE)
      call glDisable(GL_CULL_FACE) ! y-flipped glyph quads have reversed winding
      call glEnable(GL_BLEND)
      call glBlendEquation(GL_FUNC_ADD)
      call glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
      call glActiveTexture(GL_TEXTURE0)
      call glBindVertexArray(textVAOos)
      call glBindTexture(GL_TEXTURE_2D, transfer(fonts%TexID,1_c_int))
      call glBindBuffer(GL_ARRAY_BUFFER, textVBOos)
      do i = 1, s%obj%nstringover
         if (s%obj%stringover(i)%depth .neqv. dobehind) cycle
         call overlay_ndc_scale(s%obj%stringover(i)%winpos,s%obj%stringover(i)%scalewithzoom,projover,overndc,overf)
         call setuniform_vec3(overndc,idxi=uniloc(u_anchored_ndc))
         call setuniform_float(overf,idxi=uniloc(u_anchored_scale))
         call setuniform_vec3(s%obj%stringover(i)%rgb,idxi=uniloc(u_textcolor))
         nvert = 0
         ! the string tracks the same zoom behavior as the other overlay items:
         ! constant on-screen size when the overlay does not scale with zoom, or
         ! scaling with the overlay's orthographic projection otherwise.
         if (.not.s%obj%stringover(i)%scalewithzoom) then
            hside = reset_zoom_hside(s)
            siz = 2 * abs(s%obj%stringover(i)%scale) / (fontbakesize_large * uiscale) / hside
         else
            siz = 2 * abs(s%obj%stringover(i)%scale) * projover(1,1) / (fontbakesize_large * uiscale)
         end if
         call calc_text_onscene_vertices(s%obj%stringover(i)%str,s%obj%stringover(i)%x,s%obj%stringover(i)%r,&
            siz,nvert,vert,shift=s%obj%stringover(i)%offset,centered=.true.)

         ! the extent of the glyphs, for the boxes of the texts (text_box)
         if (allocated(s%gl%textover_ext)) then
            if (size(s%gl%textover_ext,2) < s%obj%nstringover) deallocate(s%gl%textover_ext)
         end if
         if (.not.allocated(s%gl%textover_ext)) allocate(s%gl%textover_ext(4,s%obj%nstringover))
         s%gl%textover_ext(:,i) = 0._c_float
         if (nvert > 0) then
            s%gl%textover_ext(1:2,i) = minval(vert(7:8,1:nvert),2)
            s%gl%textover_ext(3:4,i) = maxval(vert(7:8,1:nvert),2)
         end if
         call glBufferSubData(GL_ARRAY_BUFFER, 0_c_intptr_t, nvert*text_vert_nf*c_sizeof(c_float), c_loc(vert))
         call glDrawArrays(GL_TRIANGLES, 0, nvert)
      end do
      call glEnable(GL_MULTISAMPLE)
      call glEnable(GL_CULL_FACE)
      call glDisable(GL_BLEND)
      call setuniform_int(0_c_int,idxi=uniloc(u_isanchored))

    end subroutine render_overlay_strings

    !> Render the legends, on top of everything. Each is laid out here,
    !> in the NDC of the render buffer, at a corner of the visible
    !> region: a box (flat triangles), then one row per species with a
    !> sphere (anchored impostor) and a label (anchored text), all sized
    !> from the height of a line of text (h).
    subroutine render_legend()
      use shapes, only: flat_vert_nf
      use representations, only: legcorner_topleft, legcorner_bottomleft, legcorner_bottomright
      use gui_main, only: ColorAtomBorder_def
      real(c_float) :: projover(4,4), vis(2), h, pad, rowh, rs, gap, bw, mrg, siz
      real(c_float) :: wtext, x0, x1, y0, y1, yc, ndc(3)
      real(c_float), allocatable, target :: vert(:,:)
      real(c_float) :: flat(flat_vert_nf,30), sph(sph_inst_nf,1)
      integer, allocatable :: iv(:)
      integer :: il, k, nflat
      integer(c_int) :: nvert
      real(c_float), parameter :: z3(3) = 0._c_float, zr4(4) = 0._c_float
      complex(c_float_complex), parameter :: zc(3) = (0._c_float,0._c_float)
      real(c_float), parameter :: bordersph = 0.1_c_float ! sphere border (fraction of its radius)

      ! the overlay projection; the extent of the visible region in NDC
      call ortho_projection(s,projover,symz=.true.)
      vis = 1._c_float - 2._c_float * s%viewuv0

      call glDisable(GL_DEPTH_TEST)
      call glDisable(GL_CULL_FACE)
      call glEnable(GL_BLEND)
      call glBlendEquation(GL_FUNC_ADD)
      call glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
      do il = 1, s%obj%nlegend
         associate(lg => s%obj%legend(il))
           if (lg%nrow <= 0) cycle

           ! layout, from the height of a line of text
           h = lg%h
           pad = 0.4_c_float * h
           rowh = 1.25_c_float * h
           rs = 0.38_c_float * h
           gap = 0.4_c_float * h
           bw = merge(0.06_c_float * h,0._c_float,lg%border)
           mrg = 0.5_c_float * h

           ! the glyphs of the labels, left-aligned with the top of the
           ! line at the origin; the widest gives the size of the box
           siz = h / (fontbakesize_large * uiscale)
           if (allocated(iv)) deallocate(iv)
           allocate(iv(lg%nrow+1))
           nvert = 0
           do k = 1, lg%nrow
              iv(k) = nvert + 1
              call calc_text_onscene_vertices(trim(lg%label(k)),z3,0._c_float,siz,nvert,vert)
           end do
           iv(lg%nrow+1) = nvert + 1
           wtext = 0._c_float
           if (nvert > 0) wtext = max(maxval(vert(7,1:nvert)),0._c_float)

           ! the box, in a corner of the visible region
           if (lg%corner == legcorner_topleft .or. lg%corner == legcorner_bottomleft) then
              x0 = -vis(1) + mrg
              x1 = x0 + 2 * pad + 2 * rs + gap + wtext
           else
              x1 = vis(1) - mrg
              x0 = x1 - (2 * pad + 2 * rs + gap + wtext)
           end if
           if (lg%corner == legcorner_bottomleft .or. lg%corner == legcorner_bottomright) then
              y0 = -vis(2) + mrg
              y1 = y0 + 2 * pad + lg%nrow * rowh
           else
              y1 = vis(2) - mrg
              y0 = y1 - (2 * pad + lg%nrow * rowh)
           end if

           ! box: the background inside the border, then the four sides
           nflat = 0
           call flat_quad(flat,nflat,x0+bw,y0+bw,x1-bw,y1-bw,(/lg%bgrgb,lg%bgalpha/))
           if (lg%border) then
              call flat_quad(flat,nflat,x0,y0,x1,y0+bw,(/lg%borderrgb,1._c_float/))
              call flat_quad(flat,nflat,x0,y1-bw,x1,y1,(/lg%borderrgb,1._c_float/))
              call flat_quad(flat,nflat,x0,y0+bw,x0+bw,y1-bw,(/lg%borderrgb,1._c_float/))
              call flat_quad(flat,nflat,x1-bw,y0+bw,x1,y1-bw,(/lg%borderrgb,1._c_float/))
           end if
           call useshader(shader_flat)
           call s%gl%draw_flat_scratch(nflat,flat)

           ! spheres: unit sphere at the anchor, scaled to radius rs
           call useshader(shader_sphere)
           call setuniform_mat4(s%world,idxi=uniloc(u_world))
           call setuniform_mat4(s%view,idxi=uniloc(u_view))
           call setuniform_mat4(projover,idxi=uniloc(u_projection))
           call setuniform_vec3(z3,idxi=uniloc(u_displ))
           call setuniform_int(1_c_int,idxi=uniloc(u_isortho))
           call setuniform_int(0_c_int,idxi=uniloc(u_upick))
           call setuniform_int(1_c_int,idxi=uniloc(u_isanchored))
           call setuniform_float(rs / projover(1,1),idxi=uniloc(u_anchored_scale))
           do k = 1, lg%nrow
              yc = y1 - pad - (k - 0.5_c_float) * rowh
              ndc = (/x0 + pad + rs, yc, 0._c_float/)
              call setuniform_vec3(ndc,idxi=uniloc(u_anchored_ndc))
              call sphere_pack(sph(:,1),z3,1._c_float,(/lg%rgb(:,k),1._c_float/),bordersph * rs / projover(1,1),&
                 ColorAtomBorder_def,zc,zr4,1._c_float,z3)
              call s%gl%draw_spheres(1,sph,.true.)
           end do

           ! labels, vertically centered in their rows
           do k = 1, lg%nrow
              if (iv(k+1) <= iv(k)) cycle
              yc = y1 - pad - (k - 0.5_c_float) * rowh
              ndc = (/x0 + pad + 2 * rs + gap, yc + 0.5_c_float * h, 0._c_float/)
              call draw_text_anchored(iv(k+1)-iv(k),vert(:,iv(k):iv(k+1)-1),ndc,lg%textrgb,projover)
           end do
         end associate
      end do
      call setuniform_int(0_c_int,idxi=uniloc(u_isanchored))
      call glDisable(GL_BLEND)
      call glEnable(GL_CULL_FACE)
      call glEnable(GL_DEPTH_TEST)

    end subroutine render_legend

    !> Render the scale bars, on top of everything. The length of each
    !> bar is its length in the scene at the current zoom (at the depth
    !> of the scene center in perspective), so it is laid out here. The
    !> bar is a 2D Drawing arrow (planar_tessellate) with the label
    !> centered on top, and the block sits in a corner of the visible
    !> region or with the center of the bar at a custom window position.
    subroutine render_scalebar()
      use shapes, only: flat_vert_nf
      use representations, only: legcorner_topleft, legcorner_bottomleft, legcorner_bottomright,&
         planar_shape, planarkind_arrow, planarheads_none, planar_tessellate, scalepos_custom
      real(c_float) :: projover(4,4), vis(2), h, mrg, gap, hb, siz, wtext, lbar, wblk
      real(c_float) :: x0, xc, xl, ybar, ytop, ndc(3), htxt, xw(2)
      real(c_float), allocatable, target :: vert(:,:)
      integer :: il
      integer(c_int) :: nvert
      real(c_float), parameter :: z3(3) = 0._c_float
      ! the bar shape and its triangles, kept between frames (the render
      ! loop is single-threaded)
      type(planar_shape), save :: sh
      type(scene_objects), save :: tobj

      if (.not.allocated(sh%x)) then
         sh%kind = planarkind_arrow
         sh%npt = 2
         sh%infront = .true.
         allocate(sh%x(2,2))
      end if
      if (.not.allocated(tobj%flatfront)) allocate(tobj%flatfront(flat_vert_nf,60))

      ! the overlay projection; the extent of the visible region in NDC
      call ortho_projection(s,projover,symz=.true.)
      vis = 1._c_float - 2._c_float * s%viewuv0

      call glDisable(GL_DEPTH_TEST)
      call glDisable(GL_CULL_FACE)
      call glEnable(GL_BLEND)
      call glBlendEquation(GL_FUNC_ADD)
      call glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
      do il = 1, s%obj%nscalebar
         associate(sb => s%obj%scalebar(il))
           ! layout, from the height of the text and the length of the bar
           h = sb%h
           mrg = 0.5_c_float * h
           gap = 0.25_c_float * h
           lbar = sb%len * ndc_per_bohr(s)
           if (lbar <= 0._c_float) cycle

           ! the style of the bar
           sh%width = sb%width
           sh%rgb = sb%rgb
           sh%heads = sb%heads

           ! half the height of the bar: the heads are wider than the line,
           ! and shrink if the bar is shorter than both together (as in
           ! planar_tessellate)
           hb = 0.5_c_float * sb%width
           if (sb%heads /= planarheads_none) &
              hb = hb * real(sh%headw * min(1d0,lbar / (2d0 * sh%headl * sh%width)),c_float)

           ! the glyphs of the label, left-aligned with the top of the
           ! line at the origin; no label, no room for it
           siz = h / (fontbakesize_large * uiscale)
           nvert = 0
           call calc_text_onscene_vertices(sb%label,z3,0._c_float,siz,nvert,vert)
           wtext = 0._c_float
           if (nvert > 0) wtext = max(maxval(vert(7,1:nvert)),0._c_float)
           htxt = 0._c_float
           if (nvert > 0) htxt = h + gap

           ! the block (label over the bar): in a corner of the visible
           ! region, or with the center of the bar at the custom position
           wblk = max(lbar,wtext)
           if (sb%corner == scalepos_custom) then
              ! the bar and its label are kept inside the visible region
              ! vertically (the label also horizontally, below)
              xw = overlay_ndc(s,sb%winpos)
              xc = xw(1)
              ybar = min(max(xw(2),-vis(2) + mrg + hb),vis(2) - mrg - hb - htxt)
           else
              if (sb%corner == legcorner_topleft .or. sb%corner == legcorner_bottomleft) then
                 xc = -vis(1) + mrg + 0.5_c_float * wblk
              else
                 xc = vis(1) - mrg - 0.5_c_float * wblk
              end if
              if (sb%corner == legcorner_bottomleft .or. sb%corner == legcorner_bottomright) then
                 ybar = -vis(2) + mrg + hb
              else
                 ybar = vis(2) - mrg - htxt - hb
              end if
           end if
           ytop = ybar + hb + htxt

           ! the bar, tessellated as a 2D Drawing arrow; a plain line has
           ! round caps, so its ends are pulled in by half its width
           xl = 0.5_c_float * lbar
           if (sb%heads == planarheads_none) xl = max(xl - 0.5_c_float * sb%width,0._c_float)
           sh%x(:,1) = (/xc - xl, ybar/)
           sh%x(:,2) = (/xc + xl, ybar/)
           tobj%nflatfront = 0
           tobj%nflatshape = 0
           call planar_tessellate(sh,tobj)
           if (tobj%nflatfront > 0) then
              call useshader(shader_flat)
              call s%gl%draw_flat_scratch(tobj%nflatfront,tobj%flatfront(:,1:tobj%nflatfront))
           end if

           ! the label, centered over the visible part of the bar (a bar
           ! longer than the view runs off its far side) and kept inside
           ! the visible region
           if (nvert > 0) then
              x0 = 0.5_c_float * (max(xc - xl,-vis(1) + mrg) + min(xc + xl,vis(1) - mrg)) - 0.5_c_float * wtext
              x0 = max(min(x0,vis(1) - mrg - wtext),-vis(1) + mrg)
              ndc = (/x0, ytop, 0._c_float/)
              call draw_text_anchored(nvert,vert(:,1:nvert),ndc,sb%textrgb,projover)
           end if
         end associate
      end do
      call glDisable(GL_BLEND)
      call glEnable(GL_CULL_FACE)
      call glEnable(GL_DEPTH_TEST)

    end subroutine render_scalebar

    !> Render the color bars, on top of everything. Each is laid out
    !> here, because the room for the tick values and the title depends
    !> on the glyphs of the large font. A vertical bar has its tick
    !> values on the right and the title on top; a horizontal bar the
    !> tick values below and the title on top. The strip sits in a
    !> corner of the visible region, or with its center at a custom
    !> window position.
    subroutine render_colorbar()
      use shapes, only: flat_vert_nf
      use representations, only: legcorner_topleft, legcorner_bottomleft, legcorner_bottomright,&
         scalepos_custom, colorbar_ncol, colorbar_nticks_max
      real(c_float) :: projover(4,4), vis(2), h, mrg, gap, tl, bw, siz, lstrip, th, wx, wy, ovt
      real(c_float) :: xs, ys, xe, ye, xw(2), wlab, wtitle, htitle, hlab, x0, y0, xt, yt, ndc(3), bc(4)
      real(c_float), allocatable, target :: vert(:,:)
      real(c_float), allocatable :: flat(:,:), wk(:)
      integer, allocatable :: iv(:)
      integer :: il, k, nflat, nt
      integer(c_int) :: nvert
      real(c_float), parameter :: z3(3) = 0._c_float

      ! the overlay projection; the extent of the visible region in NDC
      call ortho_projection(s,projover,symz=.true.)
      vis = 1._c_float - 2._c_float * s%viewuv0

      call glDisable(GL_DEPTH_TEST)
      call glDisable(GL_CULL_FACE)
      call glEnable(GL_BLEND)
      call glBlendEquation(GL_FUNC_ADD)
      call glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
      allocate(iv(colorbar_nticks_max+2),wk(colorbar_nticks_max+1))
      allocate(flat(flat_vert_nf,6*(colorbar_ncol-1+4+colorbar_nticks_max)))
      do il = 1, s%obj%ncolorbar
         associate(cb => s%obj%colorbar(il))
           nt = cb%ntick

           ! layout, from the height of the text; (wx,wy) = strip extents
           h = cb%h
           mrg = 0.5_c_float * h
           gap = 0.25_c_float * h
           tl = 0.3_c_float * h
           bw = merge(0.06_c_float * h,0._c_float,cb%border)
           th = cb%thick
           lstrip = cb%length * 2._c_float * merge(vis(2),vis(1),cb%vertical)
           if (lstrip <= 0._c_float .or. th <= 0._c_float) cycle
           wx = merge(th,lstrip,cb%vertical)
           wy = merge(lstrip,th,cb%vertical)

           ! the glyphs of the tick values and of the title (last), each
           ! left-aligned with the top of the line at the origin
           siz = h / (fontbakesize_large * uiscale)
           nvert = 0
           do k = 1, nt
              iv(k) = nvert + 1
              call calc_text_onscene_vertices(trim(cb%ticklabel(k)),z3,0._c_float,siz,nvert,vert)
           end do
           iv(nt+1) = nvert + 1
           call calc_text_onscene_vertices(cb%title,z3,0._c_float,siz,nvert,vert)
           iv(nt+2) = nvert + 1
           do k = 1, nt + 1
              wk(k) = 0._c_float
              if (iv(k+1) > iv(k)) wk(k) = max(maxval(vert(7,iv(k):iv(k+1)-1)),0._c_float)
           end do
           wlab = maxval(wk(1:nt))
           wtitle = wk(nt+1)
           htitle = 0._c_float
           if (iv(nt+2) > iv(nt+1)) htitle = h + gap
           hlab = 0._c_float
           if (wlab > 0._c_float) hlab = h
           ! the title is centered over the strip: what it overhangs each
           ! side of it, for a title no wider than the view
           ovt = 0.5_c_float * (min(wtitle,2._c_float * (vis(1) - mrg)) - wx)

           ! (xs,ys) = the lower left corner of the strip
           if (cb%corner == scalepos_custom) then
              xw = overlay_ndc(s,cb%winpos)
              xs = xw(1) - 0.5_c_float * wx
              ys = xw(2) - 0.5_c_float * wy
           elseif (cb%vertical) then
              ! the tick values overhang the ends of the strip by half a line
              if (cb%corner == legcorner_topleft .or. cb%corner == legcorner_bottomleft) then
                 xs = -vis(1) + mrg + max(bw,ovt)
              else
                 xs = vis(1) - mrg - max(th + bw + tl + gap + wlab,th + ovt)
              end if
              if (cb%corner == legcorner_bottomleft .or. cb%corner == legcorner_bottomright) then
                 ys = -vis(2) + mrg + 0.5_c_float * hlab + bw
              else
                 ys = vis(2) - mrg - htitle - 0.5_c_float * hlab - bw - lstrip
              end if
           else
              ! the first and last tick values overhang the ends by half their width
              if (cb%corner == legcorner_topleft .or. cb%corner == legcorner_bottomleft) then
                 xs = -vis(1) + mrg + max(bw,0.5_c_float * wk(1),ovt)
              else
                 xs = vis(1) - mrg - lstrip - max(bw,0.5_c_float * wk(nt),ovt)
              end if
              if (cb%corner == legcorner_bottomleft .or. cb%corner == legcorner_bottomright) then
                 ys = -vis(2) + mrg + bw
                 if (hlab > 0._c_float) ys = ys + max(tl,bw) + gap + hlab
              else
                 ys = vis(2) - mrg - bw - htitle - th
              end if
           end if
           ! (xe,ye) = the upper right corner of the strip
           xe = xs + wx
           ye = ys + wy

           ! the strip: one quad per pair of consecutive colors, the colors
           ! interpolated between them; the border and the tick marks
           nflat = 0
           do k = 1, colorbar_ncol - 1
              x0 = real(k-1,c_float) / real(colorbar_ncol-1,c_float) * lstrip
              xt = real(k,c_float) / real(colorbar_ncol-1,c_float) * lstrip
              if (cb%vertical) then
                 call flat_quad_grad(flat,nflat,xs,ys+x0,xe,ys+xt,cb%rgb(:,k),cb%rgb(:,k+1),.true.)
              else
                 call flat_quad_grad(flat,nflat,xs+x0,ys,xs+xt,ye,cb%rgb(:,k),cb%rgb(:,k+1),.false.)
              end if
           end do
           if (cb%border) then
              bc = (/cb%borderrgb,1._c_float/)
              call flat_quad(flat,nflat,xs-bw,ys-bw,xe+bw,ys,bc)
              call flat_quad(flat,nflat,xs-bw,ye,xe+bw,ye+bw,bc)
              call flat_quad(flat,nflat,xs-bw,ys,xs,ye,bc)
              call flat_quad(flat,nflat,xe,ys,xe+bw,ye,bc)
              do k = 1, nt
                 if (cb%vertical) then
                    yt = ys + cb%tickpos(k) * lstrip
                    call flat_quad(flat,nflat,xe,yt-0.5_c_float*bw,xe+bw+tl,yt+0.5_c_float*bw,bc)
                 else
                    xt = xs + cb%tickpos(k) * lstrip
                    call flat_quad(flat,nflat,xt-0.5_c_float*bw,ys-bw-tl,xt+0.5_c_float*bw,ys,bc)
                 end if
              end do
           end if
           call useshader(shader_flat)
           call s%gl%draw_flat_scratch(nflat,flat(:,1:nflat))

           ! the tick values
           do k = 1, nt
              if (iv(k+1) <= iv(k)) cycle
              if (cb%vertical) then
                 yt = ys + cb%tickpos(k) * lstrip
                 ndc = (/xs + th + bw + tl + gap, yt + 0.5_c_float * h, 0._c_float/)
              else
                 xt = xs + cb%tickpos(k) * lstrip
                 ndc = (/xt - 0.5_c_float * wk(k), ys - max(tl,bw) - gap, 0._c_float/)
              end if
              call draw_text_anchored(iv(k+1)-iv(k),vert(:,iv(k):iv(k+1)-1),ndc,cb%textrgb,projover)
           end do

           ! the title, centered over the strip (and over the top tick
           ! value if vertical) and kept inside the view (a custom
           ! position, or a title wider than the view), then displaced
           if (htitle > 0._c_float) then
              x0 = xs + 0.5_c_float * (wx - wtitle)
              y0 = ye + bw + gap + h
              if (cb%vertical) y0 = y0 + 0.5_c_float * hlab
              x0 = max(min(x0,vis(1) - mrg - wtitle),-vis(1) + mrg)
              ndc = (/x0 + cb%titleoff(1), y0 + cb%titleoff(2), 0._c_float/)
              call draw_text_anchored(iv(nt+2)-iv(nt+1),vert(:,iv(nt+1):iv(nt+2)-1),ndc,cb%textrgb,projover)
           end if
         end associate
      end do
      call glDisable(GL_BLEND)
      call glEnable(GL_CULL_FACE)
      call glEnable(GL_DEPTH_TEST)

    end subroutine render_colorbar

    !> Draw the n on-scene text vertices vert (calc_text_onscene_vertices,
    !> scaled to NDC) as an anchored overlay at the NDC point ndc, with
    !> color rgb and the overlay projection projover.
    subroutine draw_text_anchored(n,vert,ndc,rgb,projover)
      integer, intent(in) :: n
      real(c_float), intent(in), target :: vert(text_vert_nf,n)
      real(c_float), intent(in) :: ndc(3), rgb(3), projover(4,4)

      real(c_float), parameter :: z3(3) = 0._c_float

      call useshader(shader_text_onscene)
      call setuniform_int(1_c_int,idxi=uniloc(u_isanchored))
      call setuniform_mat4(s%world,idxi=uniloc(u_world))
      call setuniform_mat4(s%view,idxi=uniloc(u_view))
      call setuniform_mat4(projover,idxi=uniloc(u_projection))
      call setuniform_vec3(z3,idxi=uniloc(u_displ))
      call setuniform_float(1._c_float,idxi=uniloc(u_anchored_scale))
      call setuniform_vec3(rgb,idxi=uniloc(u_textcolor))
      call setuniform_vec3(ndc,idxi=uniloc(u_anchored_ndc))
      call glActiveTexture(GL_TEXTURE0)
      call glBindVertexArray(textVAOos)
      call glBindTexture(GL_TEXTURE_2D, transfer(fonts%TexID,1_c_int))
      call glBindBuffer(GL_ARRAY_BUFFER, textVBOos)
      call glDisable(GL_MULTISAMPLE)
      call glBufferSubData(GL_ARRAY_BUFFER, 0_c_intptr_t, n*text_vert_nf*c_sizeof(c_float), c_loc(vert))
      call glDrawArrays(GL_TRIANGLES, 0, int(n,c_int))
      call glEnable(GL_MULTISAMPLE)
      call glBindBuffer(GL_ARRAY_BUFFER, 0)
      call glBindVertexArray(0)
      call setuniform_int(0_c_int,idxi=uniloc(u_isanchored))

    end subroutine draw_text_anchored

    !> Append the two triangles of the rectangle (xa,ya)-(xb,yb) with
    !> color rgba to the n flat vertices in flat.
    subroutine flat_quad(flat,n,xa,ya,xb,yb,rgba)
      use shapes, only: flat_vert_nf
      real(c_float), intent(inout) :: flat(flat_vert_nf,*)
      integer, intent(inout) :: n
      real(c_float), intent(in) :: xa, ya, xb, yb, rgba(4)

      flat(1:3,n+1) = (/xa,ya,0._c_float/)
      flat(1:3,n+2) = (/xb,ya,0._c_float/)
      flat(1:3,n+3) = (/xb,yb,0._c_float/)
      flat(1:3,n+4) = (/xa,ya,0._c_float/)
      flat(1:3,n+5) = (/xb,yb,0._c_float/)
      flat(1:3,n+6) = (/xa,yb,0._c_float/)
      flat(4:7,n+1:n+6) = spread(rgba,2,6)
      n = n + 6

    end subroutine flat_quad

    !> Append the two triangles of the rectangle (xa,ya)-(xb,yb) to the
    !> n flat vertices in flat, opaque, with color rgba at the low end
    !> and rgbb at the high end: the bottom (ya) and top (yb) edges if
    !> vertical, else the left (xa) and right (xb) edges.
    subroutine flat_quad_grad(flat,n,xa,ya,xb,yb,rgba,rgbb,vertical)
      use shapes, only: flat_vert_nf
      real(c_float), intent(inout) :: flat(flat_vert_nf,*)
      integer, intent(inout) :: n
      real(c_float), intent(in) :: xa, ya, xb, yb, rgba(3), rgbb(3)
      logical, intent(in) :: vertical

      real(c_float) :: c(3,4)

      ! colors of the corners (xa,ya), (xb,ya), (xb,yb), (xa,yb)
      if (vertical) then
         c = reshape((/rgba,rgba,rgbb,rgbb/),(/3,4/))
      else
         c = reshape((/rgba,rgbb,rgbb,rgba/),(/3,4/))
      end if
      flat(1:3,n+1) = (/xa,ya,0._c_float/)
      flat(1:3,n+2) = (/xb,ya,0._c_float/)
      flat(1:3,n+3) = (/xb,yb,0._c_float/)
      flat(1:3,n+4) = (/xa,ya,0._c_float/)
      flat(1:3,n+5) = (/xb,yb,0._c_float/)
      flat(1:3,n+6) = (/xa,yb,0._c_float/)
      flat(4:6,n+1) = c(:,1)
      flat(4:6,n+2) = c(:,2)
      flat(4:6,n+3) = c(:,3)
      flat(4:6,n+4) = c(:,1)
      flat(4:6,n+5) = c(:,3)
      flat(4:6,n+6) = c(:,4)
      flat(7,n+1:n+6) = 1._c_float
      n = n + 6

    end subroutine flat_quad_grad

    !> Last index of the run of overlay items starting at i that share the same
    !> window placement (winpos and scalewithzoom) as item i.
    function over_group_end(arr,ntot,i) result(j)
      type(dl_cylinder_over), intent(in) :: arr(:)
      integer, intent(in) :: ntot, i
      integer :: j

      j = i
      do while (j < ntot)
         if (arr(j+1)%winpos(1) /= arr(i)%winpos(1) .or. arr(j+1)%winpos(2) /= arr(i)%winpos(2) .or. &
            (arr(j+1)%scalewithzoom .neqv. arr(i)%scalewithzoom)) exit
         j = j + 1
      end do

    end function over_group_end

    ! Draw all filled rectangles. The unit quad (corners +/-1,+/-1,0)
    ! is mapped onto each rectangle by a model matrix whose first two
    ! columns are the in-plane half-edge vectors and whose translation
    ! is the rectangle center. The bound shader/uniform state must
    ! already render flat (object_type=2 in the simple shader).
    subroutine draw_all_planes()
      use tools_math, only: cross_cfloat
      integer :: i, n
      real(c_float) :: m(4,4), nrm(3)

      call ensure_pack(s%gl%packmesh,mesh_inst_nf,s%obj%nplane)
      n = 0
      do i = 1, s%obj%nplane
         nrm = cross_cfloat(s%obj%plane(i)%e1,s%obj%plane(i)%e2)
         if (norm2(nrm) > 1e-10_c_float) nrm = nrm / norm2(nrm)
         m = 0._c_float
         m(4,4) = 1._c_float
         m(1:3,1) = s%obj%plane(i)%e1
         m(1:3,2) = s%obj%plane(i)%e2
         m(1:3,3) = nrm
         m(1:3,4) = s%obj%plane(i)%x
         n = n + 1
         call mesh_pack(s%gl%packmesh(:,n),m,(/s%obj%plane(i)%rgb,s%obj%plane(i)%alpha/))
      end do
      call s%gl%draw_mesh(glb_plane,quadnel,n,s%gl%packmesh)
      s%gl%nplane_inst = n

    end subroutine draw_all_planes

    ! Draw all filled triangles. The unit reference triangle (corners
    ! (0,0,0),(1,0,0),(0,1,0)) is mapped onto each triangle by a model matrix
    ! whose first two columns are (x2-x1) and (x3-x1) and whose translation is
    ! x1. The bound shader/uniform state must already render flat (object_type=2).
    subroutine draw_all_triangles()
      use tools_math, only: cross_cfloat
      integer :: i, n
      real(c_float) :: m(4,4), nrm(3), p1(3), p2(3), p3(3)

      ! the model matrix maps the reference triangle onto the equilibrium
      ! vertices; the vibration displacement is applied in the vertex shader
      ! from the per-corner deltas
      call ensure_pack(s%gl%packmesh,mesh_inst_nf,s%obj%ntriangle)
      n = 0
      do i = 1, s%obj%ntriangle
         p1 = s%obj%triangle(i)%x1
         p2 = s%obj%triangle(i)%x2
         p3 = s%obj%triangle(i)%x3
         nrm = cross_cfloat(p2 - p1,p3 - p1)
         if (norm2(nrm) > 1e-10_c_float) nrm = nrm / norm2(nrm)
         m = 0._c_float
         m(4,4) = 1._c_float
         m(1:3,1) = p2 - p1
         m(1:3,2) = p3 - p1
         m(1:3,3) = nrm
         m(1:3,4) = p1
         n = n + 1
         call mesh_pack(s%gl%packmesh(:,n),m,(/s%obj%triangle(i)%rgb,s%obj%triangle(i)%alpha/),&
            s%obj%triangle(i)%x1delta,s%obj%triangle(i)%x2delta,s%obj%triangle(i)%x3delta)
      end do
      call s%gl%draw_mesh(glb_tri,trinel,n,s%gl%packmesh)
      s%gl%ntri_inst = n

    end subroutine draw_all_triangles

    !> Draw the measure selections
    subroutine draw_all_mselections()
      use gui_main, only: ColorMeasureSelect
      use representations, only: atomborder_def
      integer :: i, j
      real(c_float) :: x(3)
      real(c_float), parameter :: zr(4) = 0._c_float

      call ensure_pack(s%gl%packsph,sph_inst_nf,s%nmsel)
      do j = 1, s%nmsel
         i = s%msel(5,j)
         ! CPU-displaced label anchor for draw_display_text (displ is zero
         ! when no animation is running)
         x = s%obj%sph(i)%x + real(displ * s%obj%sph(i)%xdelta,c_float)
         call sphere_pack(s%gl%packsph(:,j),s%obj%sph(i)%x,s%obj%sph(i)%r + msel_thickness,&
            ColorMeasureSelect(:,j),real(atomborder_def,c_float),(/0._c_float,0._c_float,0._c_float/),&
            s%obj%sph(i)%xdelta,zr,1._c_float,(/0._c_float,0._c_float,0._c_float/))
         radsel(j) = s%obj%sph(i)%r + msel_thickness
         xsel(:,j) = x
      end do
      call s%gl%draw_spheres(s%nmsel,s%gl%packsph,.true.)

    end subroutine draw_all_mselections

    !> Draw the highlights on the scene
    subroutine draw_highlights()
      use systems, only: sysc
      use representations, only: atomborder_def
      use gui_main, only: ColorAtomBorder_def
      integer :: i, id, n
      logical :: ownborder
      real(c_float) :: rgba(4), border, rgbborder(3)
      real(c_float), parameter :: zr(4) = 0._c_float

      ! initial checks
      if (s%isinit < 2) return
      if (.not.allocated(sysc(s%id)%highlight_rgba).and.&
         .not.allocated(sysc(s%id)%highlight_rgba_transient)) return

      ! the highlight covers the atom, so it carries the outline: either
      ! the one this system asked for, or none (the border in the fill
      ! color) for a plain highlight
      ownborder = (sysc(s%id)%highlight_border > 0._c_float)
      border = real(atomborder_def,c_float)
      rgbborder = ColorAtomBorder_def
      if (ownborder) border = sysc(s%id)%highlight_border

      ! highlight the spheres
      call ensure_pack(s%gl%packsph,sph_inst_nf,s%obj%nsph)
      n = 0
      do i = 1, s%obj%nsph
         id = s%obj%sph(i)%idx(1)
         ! skip any non-atom sphere (idx < 1): it carries no cell-atom index and
         ! is not present in the per-atom highlight arrays
         if (id < 1) cycle
         rgba = -1._c_float
         if (allocated(sysc(s%id)%highlight_rgba_transient)) &
            rgba = sysc(s%id)%highlight_rgba_transient(:,id)
         if (any(rgba < 0).and.allocated(sysc(s%id)%highlight_rgba)) &
            rgba = sysc(s%id)%highlight_rgba(:,id)
         if (all(rgba >= 0)) then
            n = n + 1
            if (.not.ownborder) rgbborder = rgba(1:3)
            call sphere_pack(s%gl%packsph(:,n),s%obj%sph(i)%x,s%obj%sph(i)%r + sel_thickness,&
               rgba,border,rgbborder,s%obj%sph(i)%xdelta,zr,1._c_float,&
               (/0._c_float,0._c_float,0._c_float/))
         end if
      end do
      call s%gl%draw_spheres(n,s%gl%packsph,.true.)

    end subroutine draw_highlights

    !> Draw the scene labels. The glyph vertices are cached in the per-scene
    !> text buffer and rebuilt only when their inputs change: the draw lists
    !> (timelastbuild) or any camera/projection quantity entering the
    !> on-screen glyph size (projection matrix, view*world third row,
    !> reset-zoom half-side, baked font size).
    subroutine draw_all_text()
      integer :: i, nvert, nv0
      real(c_float) :: hside, siz, x(3), wclip, href
      real(c_float) :: p4(4), c4(4), ndc1(2), ndc2(2), dir(2), perp(2), off2(2), theta, dn, offmag
      logical :: rebuild

      ! constant-size ("fixedscreen") labels clamp the reset-zoom reference
      ! half-width to this value, so their on-screen size stops shrinking once
      ! the system is larger than a molecule-sized scene (keeps them legible)
      real(c_float), parameter :: fixedscreen_hmax = 8._c_float

      if (s%obj%nstring <= 0) return

      ! half-window size at the reset zoom (constant on-screen size labels)
      hside = reset_zoom_hside(s)

      ! decide whether the cached glyph vertices are still valid
      rebuild = .not.s%gl%text_valid
      if (.not.rebuild) rebuild = (s%gl%timebuildtext /= s%timelastbuild)
      if (.not.rebuild) rebuild = any(s%gl%text_proj /= s%projection)
      if (.not.rebuild) rebuild = any(s%gl%text_vw3 /= vw(3,:))
      ! oriented labels depend on view*world
      if (.not.rebuild) then
         if (any(s%gl%text_vw1 /= vw(1,:)) .or. any(s%gl%text_vw2 /= vw(2,:))) &
            rebuild = any(s%obj%string(1:s%obj%nstring)%oriented)
      end if
      if (.not.rebuild) rebuild = (s%gl%text_hside /= hside) .or.&
         (s%gl%text_fontsize /= fontbakesize_large)

      if (rebuild) then
         ! rebuild the concatenated glyph vertices for all labels and upload
         ! them once
         call ensure_pack(s%gl%text_first,s%obj%nstring)
         call ensure_pack(s%gl%text_count,s%obj%nstring)
         nvert = 0
         do i = 1, s%obj%nstring
            nv0 = nvert
            x = s%obj%string(i)%x
            if (s%obj%string(i)%scale > 0._c_float) then
               ! constant on-screen size (projection-independent). For fixedscreen
               ! labels clamp the reference half-width so the label stays legible
               ! on very large systems instead of shrinking away.
               href = hside
               if (s%obj%string(i)%fixedscreen) href = min(hside,fixedscreen_hmax)
               siz = 2 * s%obj%string(i)%scale / (fontbakesize_large * uiscale) / href
            else
               ! scale with zoom (projection-aware): divide by the anchor
               ! clip-space w so the label foreshortens with depth under
               ! perspective
               wclip = s%projection(4,3) * (vw(3,1)*x(1)+vw(3,2)*x(2)+vw(3,3)*x(3)+vw(3,4)) + s%projection(4,4)
               wclip = max(wclip,1e-4_c_float) ! guard anchors at/behind the camera (perspective); =1 in ortho
               siz = 2 * abs(s%obj%string(i)%scale) * s%projection(1,1) / (fontbakesize_large * uiscale) / wclip
            end if
            if (s%obj%string(i)%oriented) then
               ! project both endpoints to NDC and orient the label along the
               ! on-screen segment, offset to the upper side. The label only
               ! falls back to horizontal when the segment projects to a point.
               ! guard the clip-space w (=1 in ortho, view depth in perspective)
               ! so an endpoint at/behind the camera plane never divides by ~0
               p4 = (/x(1),x(2),x(3),1._c_float/)
               c4 = matmul(s%projection,matmul(vw,p4))
               ndc1 = c4(1:2) / max(c4(4),1e-4_c_float)
               p4 = (/s%obj%string(i)%x2(1),s%obj%string(i)%x2(2),s%obj%string(i)%x2(3),1._c_float/)
               c4 = matmul(s%projection,matmul(vw,p4))
               ndc2 = c4(1:2) / max(c4(4),1e-4_c_float)
               offmag = 0.55_c_float * (fontbakesize_large * uiscale) * siz
               dir = ndc2 - ndc1
               dn = norm2(dir)
               if (dn > 1e-6_c_float) then
                  dir = dir / dn
                  if (dir(1) < 0._c_float) dir = -dir ! read left-to-right
                  theta = atan2(dir(2),dir(1)) ! always run the label along the segment
                  perp = (/-dir(2),dir(1)/) ! points to the upper side (perp(2)=dir(1)>=0)
                  off2 = perp * offmag
               else
                  theta = 0._c_float ! segment perpendicular to the screen: horizontal, shifted up
                  off2 = (/0._c_float,offmag/)
               end if
               call calc_text_onscene_vertices(s%obj%string(i)%str,x,s%obj%string(i)%r,&
                  siz,nvert,s%gl%packtext,shift=s%obj%string(i)%offset,centered=.true.,&
                  xdelta=s%obj%string(i)%xdelta,angle=theta,off2=off2)
            else
               call calc_text_onscene_vertices(s%obj%string(i)%str,x,s%obj%string(i)%r,&
                  siz,nvert,s%gl%packtext,shift=s%obj%string(i)%offset,centered=.true.,&
                  xdelta=s%obj%string(i)%xdelta)
            end if
            s%gl%text_first(i) = nv0
            s%gl%text_count(i) = nvert - nv0
         end do
         call s%gl%upload_text(nvert,s%gl%packtext)

         ! stamp the validity keys
         s%gl%text_valid = .true.
         s%gl%timebuildtext = s%timelastbuild
         s%gl%text_proj = s%projection
         s%gl%text_vw1 = vw(1,:)
         s%gl%text_vw2 = vw(2,:)
         s%gl%text_vw3 = vw(3,:)
         s%gl%text_hside = hside
         s%gl%text_fontsize = fontbakesize_large
      end if

      ! draw each label from the cached buffer with its own color
      call glBindVertexArray(s%gl%textVAO)
      do i = 1, s%obj%nstring
         if (s%gl%text_count(i) <= 0) cycle
         call setuniform_vec3(s%obj%string(i)%rgb,idxi=uniloc(u_textcolor))
         if (.not.s%obj%string(i)%depth) call glDisable(GL_DEPTH_TEST)
         call glDrawArrays(GL_TRIANGLES, int(s%gl%text_first(i),c_int), int(s%gl%text_count(i),c_int))
         if (.not.s%obj%string(i)%depth) call glEnable(GL_DEPTH_TEST)
      end do
      call glBindVertexArray(0)

    end subroutine draw_all_text

    !> Draw the measure-selection numerals. At most 4 short strings, streamed
    !> through the shared on-scene text buffer every frame (not cached).
    subroutine draw_display_text()
      integer :: j
      real(c_float) :: siz, wclip
      integer(c_int) :: nvert
      real(c_float), allocatable, target :: vert(:,:)

      ! these labels always scale with zoom (no constant-size clamp)
      call glBindVertexArray(textVAOos)
      call glBindBuffer(GL_ARRAY_BUFFER, textVBOos)
      do j = 1, s%nmsel
         call setuniform_vec3((/1._c_float,1._c_float,1._c_float/),idxi=uniloc(u_textcolor))
         wclip = s%projection(4,3) * (vw(3,1)*xsel(1,j)+vw(3,2)*xsel(2,j)+vw(3,3)*xsel(3,j)+vw(3,4)) + s%projection(4,4)
         wclip = max(wclip,1e-4_c_float) ! guard anchors at/behind the camera (perspective); =1 in ortho
         siz = sel_label_size * s%projection(1,1) / (fontbakesize_large * uiscale) / wclip
         nvert = 0
         ! the xsel anchors are already CPU-displaced (see draw_all_mselections);
         ! xdelta is deliberately omitted here, or the numerals would displace twice
         call calc_text_onscene_vertices(string(j),xsel(:,j),radsel(j),siz,nvert,vert,centered=.true.)
         call glBufferSubData(GL_ARRAY_BUFFER, 0_c_intptr_t, nvert*text_vert_nf*c_sizeof(c_float), c_loc(vert))
         call glDrawArrays(GL_TRIANGLES, 0, nvert)
      end do
      call glBindBuffer(GL_ARRAY_BUFFER, 0)
      call glBindVertexArray(0)

    end subroutine draw_display_text

  end subroutine scene_render

  !> Draw the scene into the pick buffer. Spheres always; cylinders only
  !> when bondpick, and then the atoms become depth-only occluders (they
  !> return no index) so that only bonds can be picked.
  module subroutine scene_render_pick(s,bondpick,atoms,latonly)
    use interfaces_cimgui
    use interfaces_opengl3
    use systems, only: sys
    use shapes, only: sph_inst_nf, cyl_inst_nf, ensure_pack
    use shaders, only: shader_sphere, shader_cylinder, useshader, setuniform_int,&
       setuniform_vec3, setuniform_mat4, uniloc, u_world, u_view,&
       u_projection, u_isortho, u_upick, u_isanchored, u_displ
    use param, only: maxzat0
    class(scene), intent(inout), target :: s
    logical, intent(in) :: bondpick
    logical, intent(in), optional :: atoms
    logical, intent(in), optional :: latonly

    integer :: i, iz, idx, n
    logical :: onlybonds, onlylat
    real(c_float) :: ridx(4), rpick
    real(c_float), parameter :: zero3(3) = 0._c_float

    ! check that the scene and system are initialized
    if (s%isinit < 2) return

    ! buffers, draw lists, camera lock, camera reset
    call scene_render_prepare(s)

    ! blending must be off: the pick colors are bit-packed indices whose alpha
    ! channel is 0.0, so any leaked blend state would zero them out
    call glDisable(GL_BLEND)

    ! set up the sphere impostor shader for picking (ray-cast so the pickable
    ! silhouette matches the visible sphere); positions are not animated
    call useshader(shader_sphere)
    call setuniform_mat4(s%world,idxi=uniloc(u_world))
    call setuniform_mat4(s%view,idxi=uniloc(u_view))
    call setuniform_mat4(s%projection,idxi=uniloc(u_projection))
    call setuniform_int(merge(1_c_int,0_c_int,s%isortho),idxi=uniloc(u_isortho))
    call setuniform_int(1_c_int,idxi=uniloc(u_upick))
    call setuniform_int(0_c_int,idxi=uniloc(u_isanchored))
    call setuniform_vec3((/0._c_float,0._c_float,0._c_float/),idxi=uniloc(u_displ))

    ! draw the atoms, critical points and lattice points, each with its loop index
    ! encoded into the pick color
    ! with bondpick and atoms, both the bonds and the atoms are pickable
    onlybonds = bondpick
    if (present(atoms)) onlybonds = bondpick .and. .not.atoms
    ! with latonly, only the lattice points: the rest is not drawn, so
    ! that a point inside an atom can be picked too
    onlylat = .false.
    if (present(latonly)) onlylat = latonly
    if (s%obj%nsph > 0) then
       call ensure_pack(s%gl%packsph,sph_inst_nf,s%obj%nsph)
       n = 0
       do i = 1, s%obj%nsph
          if (onlylat .and. s%obj%sph(i)%latidx(4) <= 0 .and. s%obj%sph(i)%kpidx(1) <= 0) cycle
          if (s%obj%sph(i)%cpidx(1) > 0 .or. s%obj%sph(i)%latidx(4) > 0 .or. s%obj%sph(i)%kpidx(1) > 0) then
             ! critical points, lattice points and special k-points:
             ! pickable (hover identity), but not when picking only
             ! bonds (the bond CPs sit on the bonds; none is a bond)
             if (onlybonds) cycle
          else
             ! draw the sphere, no gradient paths
             idx = s%obj%sph(i)%idx(1)
             ! skip any non-atom sphere (idx < 1): it carries no cell-atom index
             ! and must not be pickable as an atom
             if (idx < 1) cycle
             ! ghost spheres are pick-only stand-ins for hidden atoms, with a
             ! radius of two bond radii: they would swallow the ends of the very
             ! bonds being picked, and no atom index is wanted here anyway
             if (onlybonds .and. s%obj%sph(i)%ghost) cycle
             iz = sys(s%id)%c%spc(sys(s%id)%c%atcel(idx)%is)%z
             if (iz >= maxzat0) cycle
          end if

          n = n + 1
          ! when picking only bonds the atoms only occlude: index zero
          ridx = 0._c_float
          if (.not.onlybonds) ridx = transfer((/i,0,0,0/),ridx)
          call sphere_pack(s%gl%packsph(:,n),s%obj%sph(i)%x,s%obj%sph(i)%r,&
             (/0._c_float,0._c_float,0._c_float,1._c_float/),0._c_float,&
             (/0._c_float,0._c_float,0._c_float/),s%obj%sph(i)%xdelta,ridx,1._c_float,&
             (/0._c_float,0._c_float,0._c_float/))
       end do
       call s%gl%draw_spheres(n,s%gl%packsph,.true.)
    end if

    ! draw the bonds, each with its loop index in the red channel of the pick
    ! color and a 1.0 in the green channel marking it as a cylinder. One plain
    ! cylinder per draw-list entry: the multi-bond and dash expansion of the
    ! visible pass is skipped, so the gaps between the strands of a double bond
    ! and between dashes are clickable too. The radius covers the strands, which
    ! the visible pass draws at 0.5*r displaced by up to 1.35*r
    if (bondpick .and. .not.onlylat .and. s%obj%ncyl > 0) then
       call useshader(shader_cylinder)
       call setuniform_mat4(s%world,idxi=uniloc(u_world))
       call setuniform_mat4(s%view,idxi=uniloc(u_view))
       call setuniform_mat4(s%projection,idxi=uniloc(u_projection))
       call setuniform_int(merge(1_c_int,0_c_int,s%isortho),idxi=uniloc(u_isortho))
       call setuniform_int(1_c_int,idxi=uniloc(u_upick))
       call setuniform_int(0_c_int,idxi=uniloc(u_isanchored))
       call setuniform_vec3((/0._c_float,0._c_float,0._c_float/),idxi=uniloc(u_displ))

       call ensure_pack(s%gl%packcyl,cyl_inst_nf,s%obj%ncyl)
       n = 0
       do i = 1, s%obj%ncyl
          ! only bonds carry an identity; axes, measurement sticks and symmetry
          ! elements are drawn from the same list and are not pickable
          if (s%obj%cyl(i)%bidx(1) <= 0) cycle
          select case (s%obj%cyl(i)%order)
          case (-1,2)
             rpick = 1.25_c_float * s%obj%cyl(i)%r
          case (3)
             rpick = 1.85_c_float * s%obj%cyl(i)%r
          case default
             rpick = 0.5_c_float * s%obj%cyl(i)%r
          end select
          n = n + 1
          ridx = 0._c_float
          ridx(1) = transfer(i,1._c_float)
          ridx(2) = 1._c_float
          call cyl_pack(s%gl%packcyl(:,n),s%obj%cyl(i)%x1,s%obj%cyl(i)%x2,rpick,&
             ridx,0._c_float,zero3,0._c_float,zero3,&
             s%obj%cyl(i)%x1delta,s%obj%cyl(i)%x2delta)
       end do
       call s%gl%draw_cylinders(n,s%gl%packcyl,.true.)
    end if

  end subroutine scene_render_pick

  !> Set the appearance defaults for the current scene.
  module subroutine scene_set_style_defaults(s)
    use gui_main, only: ColorSceneBg_def
    class(scene), intent(inout), target :: s

    integer :: i

    s%bgcolor = ColorSceneBg_def
    do i = 1, s%nrep
       s%rep(i)%uc%rgb = 0._c_float
    end do

  end subroutine scene_set_style_defaults

  !> Copy camera parameters from scene si to the current scene. If an
  !> integer is given instead, search the system list for the most
  !> recent render in group idx and, if found, copy the camera
  !> parameters from that scene.
  module subroutine scene_cam_copy(s,si)
    class(scene), intent(inout), target :: s
    type(scene), intent(in), target :: si

    type(scene_camera) :: cam

    s%camratio = si%camratio
    call si%cam_get(cam)
    call s%cam_put(cam)

  end subroutine scene_cam_copy

  !> The camera of the scene, as it is saved.
  module subroutine scene_cam_get(s,cam)
    class(scene), intent(in) :: s
    type(scene_camera), intent(out) :: cam

    cam%camresetdist = s%camresetdist
    cam%isortho = s%isortho
    cam%ortho_fov = s%ortho_fov
    cam%persp_fov = s%persp_fov
    cam%campos = s%campos
    cam%camfront = s%camfront
    cam%camup = s%camup
    cam%world = s%world

  end subroutine scene_cam_get

  !> Set the camera of the scene to cam (from scene_cam_get) and make
  !> the view and projection matrices from it.
  module subroutine scene_cam_put(s,cam)
    use interfaces_glfw, only: glfwGetTime
    class(scene), intent(inout), target :: s
    type(scene_camera), intent(in) :: cam

    s%camresetdist = cam%camresetdist
    s%isortho = cam%isortho
    s%ortho_fov = cam%ortho_fov
    s%persp_fov = cam%persp_fov
    s%campos = cam%campos
    s%camfront = cam%camfront
    s%camup = cam%camup
    s%world = cam%world
    call s%update_view_matrix()
    call s%update_projection_matrix()
    s%timelastcamchange = glfwGetTime()
    s%forceresetcam = .false.
    s%iscaminit = .true.

  end subroutine scene_cam_put

  !> Write the camera to a new JSON object "camera" under p.
  module subroutine scene_camera_write_json(cam,json,p)
    use json_module, only: json_value, json_core
    class(scene_camera), intent(in) :: cam
    type(json_core), intent(inout) :: json
    type(json_value), pointer, intent(inout) :: p

    type(json_value), pointer :: o

    call json%create_object(o,'camera')
    call json%add(p,o)
    call json%add(o,'isortho',cam%isortho)
    call json%add(o,'ortho_fov',real(cam%ortho_fov,8))
    call json%add(o,'persp_fov',real(cam%persp_fov,8))
    call json%add(o,'camresetdist',real(cam%camresetdist,8))
    call json%add(o,'campos',real(cam%campos,8))
    call json%add(o,'camfront',real(cam%camfront,8))
    call json%add(o,'camup',real(cam%camup,8))
    call json%add(o,'world',real(reshape(cam%world,(/16/)),8))

  end subroutine scene_camera_write_json

  !> Read the camera from the JSON object p (written by
  !> scene_camera_write_json). ok is false, and the camera is not to
  !> be used, if any of it is missing or malformed.
  module function scene_camera_read_json(cam,json,p) result(ok)
    use json_module, only: json_value, json_core
    class(scene_camera), intent(inout) :: cam
    type(json_core), intent(inout) :: json
    type(json_value), pointer, intent(in) :: p
    logical :: ok

    real*8 :: x(16)
    logical :: found

    ok = .false.
    call json%get(p,'isortho',cam%isortho,found)
    if (.not.found) return
    if (.not.get_vec('ortho_fov',x(1:1))) return
    cam%ortho_fov = real(x(1),c_float)
    if (.not.get_vec('persp_fov',x(1:1))) return
    cam%persp_fov = real(x(1),c_float)
    if (.not.get_vec('camresetdist',x(1:1))) return
    cam%camresetdist = real(x(1),c_float)
    if (.not.get_vec('campos',x(1:3))) return
    cam%campos = real(x(1:3),c_float)
    if (.not.get_vec('camfront',x(1:3))) return
    cam%camfront = real(x(1:3),c_float)
    if (.not.get_vec('camup',x(1:3))) return
    cam%camup = real(x(1:3),c_float)
    if (.not.get_vec('world',x)) return
    cam%world = reshape(real(x,c_float),(/4,4/))
    ok = .true.

  contains
    ! the reals at key (a number if size(v) is 1, else an array of
    ! that size) in v; false if missing or of another size
    function get_vec(key,v) result(isok)
      character*(*), intent(in) :: key
      real*8, intent(out) :: v(:)
      logical :: isok

      real*8, allocatable :: rv(:)
      logical :: fnd

      isok = .false.
      if (size(v) == 1) then
         call json%get(p,key,v(1),fnd)
         isok = fnd
         return
      end if
      call json%get(p,key,rv,fnd)
      if (.not.fnd) return
      if (size(rv) /= size(v)) return
      v = rv
      isok = .true.

    end function get_vec
  end function scene_camera_read_json

  !> Zoom in and out towards the center of the scene by a factor equal
  !> to ratio. min_zoom and max_zoom apply.
  module subroutine scene_cam_zoom(s,ratio)
    use interfaces_glfw, only: glfwGetTime
    use utils, only: mult
    class(scene), intent(inout), target :: s
    real(c_float), intent(in) :: ratio

    real(c_float) :: xc(3), pos3(3), d

    ! calculate scene center in tworld coordinates
    call mult(xc,s%world,s%scenecenter)

    ! scale the vector from camera position to scene center
    pos3 = s%campos - xc
    pos3 = pos3 - ratio * pos3

    ! the limits apply to the depth of the scene center in front of the
    ! camera, which is what sets the zoom in the projections (see
    ! camera_depth), and not to the length of the vector, which is
    ! longer after a pan
    d = -dot_product(pos3,s%camfront)
    if (d > 1e-10_c_float) &
       pos3 = pos3 * (min(max(d,min_zoom),max_zoom * s%scenerad) / d)

    ! move the camera
    call s%cam_move(xc + pos3)

  end subroutine scene_cam_zoom

  !> Move camera to position xc (tworld coordinates).
  module subroutine scene_cam_move(s,xc)
    use interfaces_glfw, only: glfwGetTime
    use utils, only: mult
    class(scene), intent(inout), target :: s
    real(c_float), intent(in) :: xc(3)

    s%campos = xc
    call s%update_view_matrix()
    call s%update_projection_matrix()
    s%timelastcamchange = glfwGetTime()

  end subroutine scene_cam_move

  !> Rotate the camera around the given axis (view coordinates) by angle ang
  !> (radians).
  module subroutine scene_cam_rotate(s,axis,ang)
    use interfaces_glfw, only: glfwGetTime
    use utils, only: translate, rotate, invmult
    class(scene), intent(inout), target :: s
    real(c_float), intent(in) :: axis(3)
    real(c_float), intent(in) :: ang

    real(c_float) :: lax, axis_(3)

    lax = norm2(axis)
    if (lax > 1e-10_c_float) then
       axis_ = axis / lax
       call invmult(axis_,s%world,notrans=.true.)
       call translate(s%world,s%scenecenter)
       call rotate(s%world,ang,axis_)
       call translate(s%world,-s%scenecenter)
       s%timelastcamchange = glfwGetTime()
    end if

  end subroutine scene_cam_rotate

  !> Show the representation menu (called from view). Return .true.
  !> if the scene needs to be rendered again. The changes go to the undo
  !> history of the system.
  module function representation_menu(s,idparent) result(changed)
    use interfaces_cimgui
    use representations, only: reptype_atoms, reptype_bonds, reptype_labels, reptype_polyhedra,&
       reptype_unitcell, reptype_axes, reptype_symelem, reptype_text, reptype_measure,&
       reptype_isosurface, reptype_shapes, reptype_cps, reptype_gpaths, reptype_planar, reptype_legend,&
       reptype_scalebar, reptype_colorbar, reptype_slice, reptype_wscell, reptype_latvec, reptype_bz,&
       reptype_reclat, reptype_reccell, reptype_recaxes, reptype_skpoints, reptype_kpath, reptype_guest,&
       reptype_surface
    use utils, only: iw_text, iw_tooltip, iw_button, iw_checkbox, iw_menuitem, iw_inputtext,&
       iw_close_button, iw_beginmenu
    use windows, only: stack_create_window, wintype_editrep
    use gui_main, only: g
    use tools_io, only: string
    use tools, only: mergesort
    class(scene), intent(inout), target :: s
    integer(c_int), intent(in) :: idparent
    logical :: changed

    integer :: i, ii, id, idum
    character(kind=c_char,len=:), allocatable, target :: str1, str3
    logical :: discol, doerase, ok
    type(ImVec2) :: szero
    integer, allocatable :: idx(:)
    integer(c_int) :: flags

    logical, save :: ttshown = .false. ! tooltip flag

    ! coordinate this with draw_view in windows@view module
    integer(c_int), parameter :: ic_closebutton = 0
    integer(c_int), parameter :: ic_viewbutton = 1
    integer(c_int), parameter :: ic_name = 2
    integer(c_int), parameter :: ic_type = 3
    integer(c_int), parameter :: ic_editbutton = 4

    ! initialization
    szero%x = 0
    szero%y = 0
    changed = .false.

    ! sort the representation array
    if (s%forcesort) then
       allocate(idx(s%nrep))
       do i = 1, s%nrep
          s%iord(i) = i
          idx(i) = s%rep(i)%iord
       end do
       call mergesort(idx,s%iord,1,s%nrep)
       deallocate(idx)
       s%forcesort = .false.
    end if

    ! representation rows
    do ii = 1, s%nrep
       i = s%iord(ii)
       if (.not.s%rep(i)%isinit) cycle

       ! close button
       doerase = .false.
       call igTableNextRow(ImGuiTableRowFlags_None, 0._c_float)
       if (igTableSetColumnIndex(ic_closebutton)) then
          str1 = "##2ic_closebutton" // string(ic_closebutton) // "," // string(i) // c_null_char
          if (iw_close_button(str1(:len(str1)-1))) doerase = .true.
       end if

       ! view button
       if (igTableSetColumnIndex(ic_viewbutton)) then
          if (iw_checkbox("##2ic_viewbutton" // string(ic_viewbutton) // "," // string(i),s%rep(i)%shown)) then
             changed = .true.
             call s%undo_note("Show/hide " // trim(s%rep(i)%name))
          end if
       end if

       ! name
       discol = .not.s%rep(i)%shown
       if (igTableSetColumnIndex(ic_name)) then
          call iw_text(trim(s%rep(i)%name),disabled=discol)

          ! name context menu
          if (igBeginPopupContextItem(c_loc(str1),ImGuiPopupFlags_MouseButtonRight)) then
             ! edit
             if (iw_menuitem("Edit")) &
                idum = stack_create_window(wintype_editrep,.true.,isys=s%id,irep=i,idparent=idparent,orraise=-1)
             call iw_tooltip("Edit this object",ttshown)

             ! duplicate
             if (iw_menuitem("Duplicate")) then
                id = s%get_new_representation_id()
                s%rep(id) = s%rep(i)
                s%rep(id)%name = trim(s%rep(i)%name) // " (copy)"
                s%icount(s%rep(i)%flavor) = s%icount(s%rep(i)%flavor) + 1
                s%icount(0) = s%icount(0) + 1
                s%rep(id)%iord = s%icount(0)
                s%rep(id)%uid = new_uid()
                s%rep(id)%kpath%isel = 0 ! the selection belongs to the editor of the original
                s%rep(id)%kpath%ihover = 0
                s%forcesort = .true.
                changed = .true.
                call s%undo_note("Duplicate " // trim(s%rep(i)%name))
             end if
             call iw_tooltip("Make a copy of this object",ttshown)

             ! show/hide
             if (iw_menuitem("Show/Hide")) then
                s%rep(i)%shown = .not.s%rep(i)%shown
                changed = .true.
                call s%undo_note("Show/hide " // trim(s%rep(i)%name))
             end if
             call iw_tooltip("Toggle hide/show of this object",ttshown)

             ! rename
             if (iw_beginmenu("Rename")) then
                if (iw_inputtext("##inputrenamerep",bufsize=1023,texta=s%rep(i)%name,width=30,grabfocus=.true.,&
                   notlive=.true.,flags=ImGuiInputTextFlags_AutoSelectAll)) then
                   call s%undo_note("Rename object")
                   call igCloseCurrentPopup()
                end if
                call igEndMenu()
             end if
             call iw_tooltip("Rename this object",ttshown)

             ! delete
             if (iw_menuitem("Delete")) &
                doerase = .true.
             call iw_tooltip("Delete this object",ttshown)

             call igEndPopup()
          end if
       end if

       ! type
       if (igTableSetColumnIndex(ic_type)) then
          if (discol) &
             call igPushStyleColor_Vec4(ImGuiCol_Text,g%Style%Colors(ImGuiCol_TextDisabled+1))
          if (s%rep(i)%type == reptype_atoms) then
             str3 = "atoms" // c_null_char
          elseif (s%rep(i)%type == reptype_bonds) then
             str3 = "bonds" // c_null_char
          elseif (s%rep(i)%type == reptype_labels) then
             str3 = "labels" // c_null_char
          elseif (s%rep(i)%type == reptype_polyhedra) then
             str3 = "polyhedra" // c_null_char
          elseif (s%rep(i)%type == reptype_unitcell) then
             str3 = "cell" // c_null_char
          elseif (s%rep(i)%type == reptype_axes) then
             str3 = "axes" // c_null_char
          elseif (s%rep(i)%type == reptype_symelem) then
             str3 = "symmetry" // c_null_char
          elseif (s%rep(i)%type == reptype_text) then
             str3 = "text" // c_null_char
          elseif (s%rep(i)%type == reptype_measure) then
             str3 = "measure" // c_null_char
          elseif (s%rep(i)%type == reptype_isosurface) then
             str3 = "isosurf" // c_null_char
          elseif (s%rep(i)%type == reptype_shapes) then
             str3 = "3d shapes" // c_null_char
          elseif (s%rep(i)%type == reptype_planar) then
             str3 = "drawing" // c_null_char
          elseif (s%rep(i)%type == reptype_legend) then
             str3 = "legend" // c_null_char
          elseif (s%rep(i)%type == reptype_scalebar) then
             str3 = "scale bar" // c_null_char
          elseif (s%rep(i)%type == reptype_colorbar) then
             str3 = "color bar" // c_null_char
          elseif (s%rep(i)%type == reptype_slice) then
             str3 = "plane map" // c_null_char
          elseif (s%rep(i)%type == reptype_wscell) then
             str3 = "ws cell" // c_null_char
          elseif (s%rep(i)%type == reptype_latvec) then
             str3 = "lattice vectors" // c_null_char
          elseif (s%rep(i)%type == reptype_bz) then
             str3 = "brillouin zone" // c_null_char
          elseif (s%rep(i)%type == reptype_reclat) then
             str3 = "lattice vectors" // c_null_char
          elseif (s%rep(i)%type == reptype_reccell) then
             str3 = "reciprocal cell" // c_null_char
          elseif (s%rep(i)%type == reptype_recaxes) then
             str3 = "reciprocal axes" // c_null_char
          elseif (s%rep(i)%type == reptype_skpoints) then
             str3 = "special points" // c_null_char
          elseif (s%rep(i)%type == reptype_kpath) then
             str3 = "k-path" // c_null_char
          elseif (s%rep(i)%type == reptype_cps) then
             str3 = "cps" // c_null_char
          elseif (s%rep(i)%type == reptype_gpaths) then
             str3 = "gpaths" // c_null_char
          elseif (s%rep(i)%type == reptype_guest) then
             str3 = "other system" // c_null_char
          elseif (s%rep(i)%type == reptype_surface) then
             str3 = "basin surface" // c_null_char
          else
             str3 = "???" // c_null_char
          end if
          flags = ImGuiSelectableFlags_SpanAllColumns
          flags = ior(flags,ImGuiSelectableFlags_AllowItemOverlap)
          flags = ior(flags,ImGuiSelectableFlags_DontClosePopups)
          flags = ior(flags,ImGuiSelectableFlags_AllowDoubleClick)
          ok = igSelectable_Bool(c_loc(str3),.false._c_bool,flags,szero)
          if (ok .and. igIsMouseDoubleClicked(ImGuiPopupFlags_MouseButtonLeft)) then
             s%rep(i)%shown = .not.s%rep(i)%shown
             changed = .true.
             call s%undo_note("Show/hide " // trim(s%rep(i)%name))
          end if

          if (discol) call igPopStyleColor(1)
       end if

       ! edit button
       if (igTableSetColumnIndex(ic_editbutton)) then
          if (iw_button("Edit##2ic_editbutton" // string(ic_editbutton) // "," // string(i))) then
             idum = stack_create_window(wintype_editrep,.true.,isys=s%id,irep=i,idparent=idparent,&
                orraise=-1)
          end if
       end if

       ! delete the representation if asked
       if (doerase) then
          call s%undo_note("Delete " // trim(s%rep(i)%name))
          call s%rep(i)%end()
          changed = .true.
       end if
    end do

  end function representation_menu

  !> Get the ID for a new representation. If necessary, reallocate the
  !> representations array.
  module function get_new_representation_id(s) result(id)
    use types, only: realloc
    use windows, only: regenerate_window_pointers
    class(scene), intent(inout), target :: s
    integer :: id

    integer :: i
    type(representation), allocatable :: aux(:)

    ! try to find an empty spot
    do i = 1, s%nrep
       if (.not.s%rep(i)%isinit) then
          id = i
          return
       end if
    end do

    ! make new representation at the end
    s%nrep = s%nrep + 1
    if (s%nrep > size(s%rep,1)) then
       allocate(aux(2*s%nrep))
       aux(1:size(s%rep,1)) = s%rep
       call move_alloc(aux,s%rep)
       call realloc(s%iord,2*s%nrep)
       call regenerate_window_pointers()
    end if
    id = s%nrep

  end function get_new_representation_id

  !> Update the projection matrix from the v_pos
  module subroutine update_projection_matrix(s)
    use interfaces_glfw, only: glfwGetTime
    use utils, only: infiniteperspective
    use param, only: pi
    class(scene), intent(inout), target :: s

    real(c_float) :: pic, znear

    pic = real(pi,c_float)

    if (s%isortho) then
       ! orthographic: the frustum half-width follows the camera depth, so
       ! moving the camera towards the scene (zoom) changes the apparent size
       call ortho_projection(s,s%projection)
    else
       ! perspective: the field of view is fixed and the apparent size follows
       ! the camera distance. The near plane is placed just in front of the
       ! scene (must be strictly positive); the far plane is at infinity. The
       ! viewport is square, so the aspect ratio is 1.
       znear = camera_depth(s) - s%scenerad
       if (znear < 0.01_c_float * s%scenerad) znear = 0.01_c_float * s%scenerad
       call infiniteperspective(s%projection,s%persp_fov * pic / 180._c_float,1._c_float,znear)
    end if

    ! the camera projection has changed: stamp the change time so consumers of
    ! the camera state (locked-camera sync, caches) see direct projection
    ! edits (e.g. the orthographic/perspective toggle), not only camera moves
    s%timelastcamchange = glfwGetTime()

  end subroutine update_projection_matrix

  !> Ratio between a window-anchored overlay object's on-screen size with "scale
  !> with zoom" off vs on.
  module function scene_overlay_zoom_factor(s) result(f)
    use param, only: pi
    class(scene), intent(in) :: s
    real(c_float) :: f

    real(c_float) :: hw2, hside

    hw2 = tan(0.5_c_float * s%ortho_fov * real(pi,c_float) / 180._c_float) * camera_depth(s)
    hw2 = max(hw2,1e-4_c_float)
    hside = reset_zoom_hside(s)
    f = hw2 / hside

  end function scene_overlay_zoom_factor

  !> Depth of the scene center in front of the camera: the distance
  !> between them along the viewing direction. The projections are built
  !> from this and not from the camera-center distance, which grows when
  !> the camera pans: the pan would then zoom out the orthographic
  !> projection and move the near plane of the perspective one.
  function camera_depth(s) result(d)
    use utils, only: mult
    class(scene), intent(in) :: s
    real(c_float) :: d

    real(c_float) :: sc(3)

    call mult(sc,s%world,s%scenecenter)
    d = dot_product(sc - s%campos,s%camfront)

  end function camera_depth

  !> NDC of the render buffer per bohr in the scene: uniform in the
  !> orthographic projection, and at the depth of the scene center in
  !> the perspective projection (its eye-space depth, not its distance
  !> to the camera, which differ after a pan).
  function ndc_per_bohr(s) result(f)
    use utils, only: mult
    class(scene), intent(in) :: s
    real(c_float) :: f

    real(c_float) :: sc(3)

    f = s%projection(1,1)
    if (.not.s%isortho) then
       call mult(sc,matmul(s%view,s%world),s%scenecenter)
       f = f / max(-sc(3),1e-4_c_float)
    end if

  end function ndc_per_bohr

  !> Half of the visible window side at the reset zoom (tworld units): the
  !> quantity scene_reset uses to place the camera. Constant on-screen-size
  !> items (labels, window-anchored overlay objects) divide by it so that the two
  !> zoom-scaling modes coincide at the reset zoom.
  function reset_zoom_hside(s) result(hside)
    class(scene), intent(in) :: s
    real(c_float) :: hside

    hside = s%camresetdist * 0.5_c_float * max(s%resetext(1),s%resetext(2))
    hside = hside * s%camratio
    ! a system with very few atoms has almost no extent, and framing it
    ! exactly fills the window with one or two spheres: keep a minimum
    ! window size so that a small molecule is shown at a sensible scale
    hside = max(hside,hside_min)

  end function reset_zoom_hside

  !> NDC of the full render texture of the window fraction winpos
  !> (fractions of the visible part of the render buffer, from the left
  !> and bottom), accounting for the cropped region (viewuv0). The
  !> texture is presented right-side up, so the bottom of the window is
  !> NDC y = -1.
  function overlay_ndc(s,winpos) result(x)
    class(scene), intent(in) :: s
    real(c_float), intent(in) :: winpos(2)
    real(c_float) :: x(2)

    x = (1._c_float - 2._c_float * s%viewuv0) * (2._c_float * winpos - 1._c_float)

  end function overlay_ndc

  !> Anchor (o, NDC of the full render texture) and zoom-compensation
  !> factor (overf) of a window-anchored overlay item at the window
  !> fraction winpos, drawn with the overlay projection projover: the
  !> overlay shaders (isanchored) place the local point x at o +
  !> (projover * mat3(view*world) * x * overf)%xy. When the item should
  !> not scale with zoom, overf shrinks/grows the geometry so that the
  !> orthographic projection leaves its on-screen size constant; hside is
  !> the half-window size at the reset zoom, so at that zoom both modes
  !> coincide (no jump when toggling).
  subroutine overlay_anchor(s,winpos,scalewithzoom,projover,o,overf)
    class(scene), intent(in) :: s
    real(c_float), intent(in) :: winpos(2)
    logical, intent(in) :: scalewithzoom
    real(c_float), intent(in) :: projover(4,4)
    real(c_float), intent(out) :: o(2), overf

    o = overlay_ndc(s,winpos)
    overf = 1._c_float
    if (.not.scalewithzoom) overf = 1._c_float / (projover(1,1) * reset_zoom_hside(s))

  end subroutine overlay_anchor

  subroutine ortho_projection(s,proj,symz)
    use utils, only: ortho
    use param, only: pi
    class(scene), intent(in) :: s
    real(c_float), intent(out) :: proj(4,4)
    logical, intent(in), optional :: symz

    real(c_float) :: hw2, zf
    logical :: sym

    sym = .false.
    if (present(symz)) sym = symz

    hw2 = tan(0.5_c_float * s%ortho_fov * real(pi,c_float) / 180._c_float) * camera_depth(s)
    ! guard against a degenerate (zero-width or zero-depth) frustum: if the
    ! camera reaches the scene center (hw2->0) or the scene has no extent
    ! (scenerad->0), the projection matrix becomes singular and its inverse
    ! (unproject) divides by zero -> SIGFPE.
    hw2 = max(hw2,1e-4_c_float)
    zf = max((s%camresetdist * max_zoom) * s%scenerad,1e-4_c_float)
    if (sym) then
       ! symmetric depth range for the window-anchored overlay: its geometry is
       ! centered at the eye origin (anchoring drops the eye translation), so a
       ! [0,zf] range would clip the half pointing toward the camera. Centering
       ! the range on z=0 keeps the whole widget inside the frustum.
       call ortho(proj,-hw2,hw2,-hw2,hw2,-zf,zf)
    else
       call ortho(proj,-hw2,hw2,-hw2,hw2,0._c_float,zf)
    end if

  end subroutine ortho_projection

  !> Update the view matrix from the v_pos, v_front, and v_up
  module subroutine update_view_matrix(s)
    use utils, only: lookat
    class(scene), intent(inout), target :: s

    call lookat(s%view,s%campos,s%campos+s%camfront,s%camup)

  end subroutine update_view_matrix

  !> Point the camera along axis iaxis (1, 2, 3 = crystallographic a, b,
  !> c; -1, -2, -3 = Cartesian x, y, z), looking at the scene from the
  !> positive side. If iup is given (same encoding), the camera is then
  !> rolled so that axis points up on the screen.
  module subroutine align_view_axis(s,iaxis,iup)
    use tools_math, only: cross
    use utils, only: rotate, translate, mult
    class(scene), intent(inout), target :: s
    integer, intent(in) :: iaxis
    integer, intent(in), optional :: iup

    real*8 :: xaxis(3), oaxis(3), raxis(3), uaxis(3)
    real(c_float) :: raxis_c(3), angle, u(3)

    ! alignment axis
    if (.not.axis_of(iaxis,xaxis)) return

    oaxis = (/0d0,0d0,1d0/)
    raxis = cross(oaxis,xaxis)
    angle = real(atan2(norm2(raxis),dot_product(oaxis,xaxis)),c_float)

    ! reset the camera position
    call s%reset()

    ! set the world matrix
    s%world = eye4
    if (angle > 1e-10_c_float) then
       raxis_c = real(raxis / norm2(raxis),c_float)
       call translate(s%world,s%scenecenter)
       call rotate(s%world,-angle,raxis_c)
       call translate(s%world,-s%scenecenter)
    end if

    ! roll about the view axis until the up axis points up on the screen
    if (present(iup)) then
       if (axis_of(iup,uaxis)) then
          call mult(u,s%world,real(uaxis,c_float),notrans=.true.)
          if (u(1)**2 + u(2)**2 > 1e-10_c_float) &
             call s%cam_rotate((/0._c_float,0._c_float,1._c_float/),atan2(u(1),u(2)))
       end if
    end if

  contains
    !> The unit vector of axis id, in the encoding above. False if id is not an axis.
    function axis_of(id,ax) result(ok)
      use systems, only: sys
      integer, intent(in) :: id
      real*8, intent(out) :: ax(3)
      logical :: ok

      ok = .true.
      if (id >= 1 .and. id <= 3) then
         ax = sys(s%id)%c%m_x2c(:,id)
      elseif (id >= -3 .and. id <= -1) then
         ax = 0d0
         ax(-id) = 1d0
      else
         ok = .false.
         return
      end if
      ax = ax / norm2(ax)

    end function axis_of
  end subroutine align_view_axis

  !> Add atom idx to the measure selection set. If idx(1) = 0,
  !> clear the measure selection.
  module subroutine select_atom(s,idx)
    use interfaces_glfw, only: glfwGetTime
    class(scene), intent(inout), target :: s
    integer, intent(in) :: idx(5)

    integer :: i, j

    ! set the last selection time
    s%timelastselect = glfwGetTime()

    ! if no atom, clear
    if (idx(1) == 0) then
       s%nmsel = 0
       return
    end if

    ! if the atom is already selected, deselect
    do i = 1, s%nmsel
       if (idx(5) == s%msel(5,i)) then
          do j = i+1, s%nmsel
             s%msel(:,j-1) = s%msel(:,j)
          end do
          s%nmsel = s%nmsel - 1
          return
       end if
    end do

    if (s%nmsel < 4) then
       ! if the atom is not known and we have space for it, add it
       s%nmsel = s%nmsel + 1
       s%msel(:,s%nmsel) = idx
    else
       ! if we have 4 atoms selected and clicked a different atom, select only that one
       s%nmsel = 1
       s%msel(:,1) = idx
    end if

  end subroutine select_atom

  !> Create a measurement from the current selection plus the clicked
  !> atom idx.  The number of currently selected atoms (nmsel) sets
  !> the kind: 1 -> distance, 2 -> angle (vertex = 2nd selected), 3 ->
  !> dihedral. The measurement is appended to the scene's measurement
  !> representation (one is created if none exists).
  module subroutine scene_toggle_measurement(s,idx)
    class(scene), intent(inout), target :: s
    integer, intent(in) :: idx(5)

    integer :: n
    integer :: aidx(4,4)

    ! build the ordered atom list (selected anchors + clicked atom);
    ! bail out if there is no valid measurement to make
    if (.not.measure_build_idx(s,idx,aidx,n)) return
    call measure_toggle(s,aidx,n)
    call s%undo_note("Add or remove measurement")

  end subroutine scene_toggle_measurement

  !> Create the measurement made of the selected atoms alone: 2 of them
  !> -> distance, 3 -> angle (vertex = 2nd selected), 4 -> dihedral. For
  !> the add binding on empty space, where there is no clicked atom to
  !> complete the selection. Does nothing with fewer than 2 selected.
  module subroutine scene_toggle_measurement_sel(s)
    class(scene), intent(inout), target :: s

    integer :: n, k
    integer :: aidx(4,4)

    if (s%nmsel < 2 .or. s%nmsel > 4) return
    n = s%nmsel
    do k = 1, n
       aidx(:,k) = s%msel(1:4,k)
    end do
    call measure_toggle(s,aidx,n)
    call s%undo_note("Add or remove measurement")

  end subroutine scene_toggle_measurement_sel


  !> Add a new representation to the scene with type itype and the
  !> given flavor.  If id is present, it returns the new
  !> representation id.
  module subroutine add_representation(s,itype,flavor,id)
    use representations, only: reptype_gpaths, reptype_bonds, reptype_is_recip, reptype_guest
    use systems, only: nsys, sys_ready, ok_system
    class(scene), intent(inout), target :: s
    integer, intent(in) :: itype
    integer, intent(in) :: flavor
    integer, intent(out), optional :: id

    integer :: id_, i

    ! an object of the other space is never added (id = 0): the two
    ! spaces have different units
    if (present(id)) id = 0
    if (reptype_is_recip(itype) .neqv. (s%space == space_recip)) return

    id_ = s%get_new_representation_id()
    call s%rep(id_)%init(s%id,itype,flavor,s%icount)

    ! a guest object: the first other system that is ready
    if (itype == reptype_guest) then
       do i = 1, nsys
          if (i == s%id .or. .not.ok_system(i,sys_ready)) cycle
          call s%rep(id_)%guest_set_system(i)
          exit
       end do
    end if

    s%forcesort = .true.
    s%forcebuildlists = .true.
    if (present(id)) id = id_

    ! an object of this kind ends the automatic one (add_cps_maybe)
    if (itype >= 1 .and. itype <= size(s%autoadded)) s%autoadded(itype) = .true.

    ! the bond cylinders hide the bond paths: a new gradient paths
    ! object hides the bonds objects (they stay in the list)
    if (itype == reptype_gpaths) then
       do i = 1, s%nrep
          if (s%rep(i)%isinit .and. s%rep(i)%type == reptype_bonds) s%rep(i)%shown = .false.
       end do
    end if

  end subroutine add_representation

  !> Note a change the user made to the objects of scene s, for the
  !> undo history of its system, if s is the scene of the system's main
  !> views (alternate views have their own). label says what changed
  !> them (the Undo/Redo menu items); gesture as in undo_note_objects.
  module subroutine scene_undo_note(s,label,gesture)
    use systems, only: sysc, nsys
    class(scene), intent(inout), target :: s
    character(len=*), intent(in) :: label
    logical, intent(in), optional :: gesture

    class(scene), pointer :: smain

    if (s%id < 1 .or. s%id > nsys) return
    smain => sysc(s%id)%sc
    if (associated(smain,s)) call sysc(s%id)%undo_note_objects(label,gesture)

  end subroutine scene_undo_note

  !> Save the objects of scene s (not the transient ones) in st
  !> (scene_objstate) for the undo history, without the neighbor stars
  !> of the bonds or the symmetry elements (their styles are marked as
  !> having none) or the caches of the isosurfaces (moved out while they
  !> are copied), and the Display. Nothing is saved from an
  !> uninitialized scene.
  module subroutine scene_objects_save(s,st)
    use representations, only: iso_cache, reptype_isosurface, gpaths_cache, reptype_gpaths,&
       slice_cache
    class(scene), intent(inout) :: s
    type(scene_objstate), intent(inout) :: st

    integer :: i, k
    type(neighstar), allocatable :: nstar(:)
    type(iso_cache) :: cache
    type(gpaths_cache) :: gcache
    type(slice_cache), allocatable :: scache

    st = scene_objstate()
    if (s%isinit == 0) return

    st%gen = s%gen
    st%nbuild = s%nbuild
    st%islot = pack((/(i,i=1,s%nrep)/),(/(s%rep(i)%isinit .and. s%rep(i)%owner == 0,i=1,s%nrep)/))
    allocate(st%rep(size(st%islot,1)))
    do k = 1, size(st%islot,1)
       i = st%islot(k)
       call move_alloc(s%rep(i)%bonds%style%nstar,nstar)
       if (s%rep(i)%type == reptype_isosurface) call s%rep(i)%iso%cache_take(cache)
       if (s%rep(i)%type == reptype_gpaths) call s%rep(i)%gpaths%cache_take(gcache)
       call move_alloc(s%rep(i)%slice%c,scache)
       st%rep(k) = s%rep(i)
       if (s%rep(i)%type == reptype_isosurface) call s%rep(i)%iso%cache_put(cache)
       if (s%rep(i)%type == reptype_gpaths) call s%rep(i)%gpaths%cache_put(gcache)
       call move_alloc(scache,s%rep(i)%slice%c)
       call move_alloc(nstar,s%rep(i)%bonds%style%nstar)
       st%rep(k)%bonds%style%rev = -1
       st%rep(k)%bonds%style%rev_nstar = -1
       call st%rep(k)%symelem%style%se%end()
       st%rep(k)%symelem%style%rev = -1
    end do
    st%disp = s%disp
    st%bgcolor = s%bgcolor

  end subroutine scene_objects_save

  !> Bring the objects of scene s in the undo history back to the state
  !> st, coming from the state stfrom (both saved with objects_save; st
  !> must be from this generation of the scene, else nothing happens and
  !> done is false): the objects in stfrom and not in st, made by the
  !> edits in between, end (none if stfrom is not given, or from another
  !> generation); the objects of st go back to their slots (or a new
  !> one, if another object took it). A bonds object keeps the neighbor
  !> stars it has now, with their revisions, if both copy those of the
  !> system (else they are made again: its bonding criteria may differ).
  !> An isosurface object keeps the caches it has now (and makes again
  !> what its settings no longer match); one made again has none. The
  !> objects keep what is under the mouse now (hover highlights). The objects in neither are left alone. The styles
  !> carry the revisions of the system they were made for, so they are
  !> made again if those are no longer the system's (and the stars of a
  !> bonds object made again, which has none). The Display too. An
  !> editor of an object that ends closes by itself, also if another
  !> object takes its slot (the objects are known by their uid).
  module subroutine scene_objects_restore(s,st,stfrom,done)
    use windows, only: regenerate_window_pointers
    use representations, only: rep_slot_of, iso_cache, reptype_isosurface, gpaths_cache,&
       reptype_gpaths, slice_cache
    class(scene), intent(inout), target :: s
    type(scene_objstate), intent(in) :: st
    type(scene_objstate), intent(in), optional :: stfrom
    logical, intent(out), optional :: done

    integer :: i, k, rev, rev_nstar, ihcps(2), ihgp(3), ihtr(2)
    type(neighstar), allocatable :: nstar(:)
    logical :: dofrom, sysnstar, live
    type(iso_cache) :: cache
    type(gpaths_cache) :: gcache
    type(slice_cache), allocatable :: scache

    if (present(done)) done = .false.
    if (.not.allocated(st%rep) .or. st%gen /= s%gen .or. s%isinit == 0) return
    dofrom = present(stfrom)
    if (dofrom) dofrom = allocated(stfrom%rep)
    if (dofrom) dofrom = (stfrom%gen == s%gen)
    if (present(done)) done = .true.

    ! the objects made since
    if (dofrom) then
       do k = 1, size(stfrom%rep,1)
          if (any(st%rep(:)%uid == stfrom%rep(k)%uid)) cycle
          i = rep_slot_of(s%rep,s%nrep,stfrom%rep(k)%uid)
          if (i > 0) call s%rep(i)%end()
       end do
    end if

    ! the objects of st, in their slots; the neighbor stars and their
    ! revisions from the object there now, if it has them
    do k = 1, size(st%rep,1)
       i = rep_slot_of(s%rep,s%nrep,st%rep(k)%uid)
       live = (i > 0)
       if (.not.live) then
          i = st%islot(k)
          if (s%rep(i)%isinit) i = s%get_new_representation_id()
       end if
       call move_alloc(s%rep(i)%bonds%style%nstar,nstar)
       rev = s%rep(i)%bonds%style%rev
       rev_nstar = s%rep(i)%bonds%style%rev_nstar
       sysnstar = s%rep(i)%bonds%style%use_sys_nstar
       ihcps = 0
       ihgp = 0
       ihtr = 0
       if (live) then
          ihcps = s%rep(i)%cps%ihover
          ihgp = s%rep(i)%gpaths%ihover
          ihtr = s%rep(i)%gpaths%thover
          if (s%rep(i)%type == reptype_isosurface) call s%rep(i)%iso%cache_take(cache)
          if (s%rep(i)%type == reptype_gpaths) call s%rep(i)%gpaths%cache_take(gcache)
          call move_alloc(s%rep(i)%slice%c,scache)
       end if
       s%rep(i) = st%rep(k)
       if (s%rep(i)%type == reptype_isosurface) call s%rep(i)%iso%cache_put(cache)
       if (s%rep(i)%type == reptype_gpaths) call s%rep(i)%gpaths%cache_put(gcache)
       ! the live values (their keys tell whether they still apply)
       if (allocated(scache)) call move_alloc(scache,s%rep(i)%slice%c)
       s%rep(i)%cps%ihover = ihcps
       s%rep(i)%gpaths%ihover = ihgp
       s%rep(i)%gpaths%thover = ihtr
       if (ihtr(1) > s%rep(i)%gpaths%ntrace) s%rep(i)%gpaths%thover = 0
       if (allocated(nstar) .and. sysnstar .and. s%rep(i)%bonds%style%use_sys_nstar) then
          call move_alloc(nstar,s%rep(i)%bonds%style%nstar)
          s%rep(i)%bonds%style%rev = rev
          s%rep(i)%bonds%style%rev_nstar = rev_nstar
       end if
    end do
    s%disp = st%disp
    s%bgcolor = st%bgcolor

    s%forcesort = .true.
    s%forcebuildlists = .true.
    s%nextbuildlists_fixcam = .true.

    ! the editors point to their objects again (in their new slot), or
    ! to none if they are gone
    call regenerate_window_pointers()

  end subroutine scene_objects_restore

  !> Add a critical points object to the scene the first time the
  !> system has a field with critical points other than the nuclei
  !> (checkpoint read on load, AUTO in the console,...), and a
  !> gradient paths object the first time it has one with bond paths.
  !> Only once per scene and kind: an object deleted by the user is not
  !> re-created, and one made by the user counts (see
  !> add_representation). Called at the start of every draw-list build.
  module subroutine scene_add_cps_maybe(s)
    use representations, only: reptype_cps, repflavor_cps, reptype_gpaths, repflavor_gpaths,&
       cps_field
    class(scene), intent(inout), target :: s

    if (s%isinit == 0) return
    if (.not.s%autoadded(reptype_cps)) then
       if (cps_field(s%id) >= 0) call s%add_representation(reptype_cps,repflavor_cps)
    end if
    if (.not.s%autoadded(reptype_gpaths)) then
       if (cps_field(s%id,withpaths=.true.) >= 0) &
          call s%add_representation(reptype_gpaths,repflavor_gpaths)
    end if

  end subroutine scene_add_cps_maybe

  !> Make sure the scene has a critical points object and, if the field
  !> has bond paths, a gradient paths object for field ifield, and that
  !> they are shown (e.g. after a critical point search).
  module subroutine scene_show_cps(s,ifield)
    use systems, only: sys
    use representations, only: reptype_cps, repflavor_cps, reptype_gpaths, repflavor_gpaths,&
       field_has_cps
    class(scene), intent(inout), target :: s
    integer, intent(in) :: ifield

    integer :: i, id
    logical :: fcps, fgp

    if (s%isinit == 0) return
    if (s%space /= space_real) return ! critical points are real-space objects
    fcps = .false.
    fgp = .false.
    do i = 1, s%nrep
       if (.not.s%rep(i)%isinit) cycle
       ! an object whose field is gone takes its fallback field first,
       ! as on the next frame (so it is not taken for another field
       ! in the same slot, and a second object made for that field)
       if (s%rep(i)%type == reptype_cps .or. s%rep(i)%type == reptype_gpaths) &
          call s%rep(i)%update()
       if (s%rep(i)%type == reptype_cps .and. s%rep(i)%cps%fref%id == ifield) then
          s%rep(i)%shown = .true.
          fcps = .true.
       elseif (s%rep(i)%type == reptype_gpaths .and. s%rep(i)%gpaths%fref%id == ifield) then
          s%rep(i)%shown = .true.
          fgp = .true.
       end if
    end do
    if (.not.fcps .and. field_has_cps(s%id,ifield)) then
       call s%add_representation(reptype_cps,repflavor_cps,id=id)
       call s%rep(id)%cps%fref%set(sys(s%id),ifield)
    end if
    if (.not.fgp .and. field_has_cps(s%id,ifield,withpaths=.true.)) then
       call s%add_representation(reptype_gpaths,repflavor_gpaths,id=id)
       call s%rep(id)%gpaths%fref%set(sys(s%id),ifield)
    end if
    s%forcebuildlists = .true.

  end subroutine scene_show_cps

  !> Show (shown = .true.) or hide every object of kind itype in this
  !> scene. If labeltype is given and the objects are being shown, it
  !> also becomes their label text type, and labelprop, if given, the
  !> atomic property they show (label type labeltype_atprop). If the
  !> kind is being shown and the scene has no object of it, one is
  !> created with the given flavor.
  module subroutine scene_set_kind_shown(s,itype,flavor,shown,labeltype,labelprop)
    use representations, only: reptype_labels
    class(scene), intent(inout), target :: s
    integer, intent(in) :: itype
    integer, intent(in) :: flavor
    logical, intent(in) :: shown
    integer, intent(in), optional :: labeltype
    character(len=*), intent(in), optional :: labelprop

    integer :: i, id
    logical :: found, changed, dotype, newprop

    ! the label text type is set on the objects being shown
    dotype = .false.
    if (present(labeltype)) dotype = shown .and. (itype == reptype_labels)

    found = .false.
    changed = .false.
    if (s%space /= space_real) return ! atoms, bonds, labels...: real-space objects
    do i = 1, s%nrep
       if (.not.s%rep(i)%isinit) cycle
       if (s%rep(i)%type /= itype) cycle
       found = .true.
       changed = changed .or. (s%rep(i)%shown .neqv. shown)
       s%rep(i)%shown = shown
       if (dotype) then
          newprop = .false.
          if (present(labelprop)) then
             newprop = (s%rep(i)%labels%apname /= labelprop)
             if (newprop) s%rep(i)%labels%apname = labelprop
          end if
          ! reset only on a change of type (keeps the shown rows)
          if (s%rep(i)%labels%type /= labeltype) then
             changed = .true.
             s%rep(i)%labels%type = labeltype
             call s%rep(i)%labels%style%reset(s%rep(i))
          elseif (newprop) then
             changed = .true.
             call s%rep(i)%labels%style%atprop_text(s%rep(i))
          end if
       end if
    end do

    ! no object of this kind yet: create one if the kind is being shown
    if (shown .and. .not.found) then
       call s%add_representation(itype,flavor,id=id) ! sets forcebuildlists
       if (dotype) then
          s%rep(id)%labels%type = labeltype
          if (present(labelprop)) s%rep(id)%labels%apname = labelprop
          call s%rep(id)%labels%style%reset(s%rep(id))
       end if
    elseif (changed) then
       s%forcebuildlists = .true.
    end if

  end subroutine scene_set_kind_shown

  !> Color the atoms of this scene by the atomic property apname of
  !> its system (on), or by element again (.not.on): the atoms objects
  !> that are shown, and the bonds objects with them (bonds can be
  !> drawn in the colors of their atoms). With on and the four options
  !> of the colormap (all of them or none), the objects that are
  !> colored by apname get them instead, and no other object changes:
  !> the colormap icmap and whether it follows the values (icmap_auto),
  !> its range maprange and whether it follows them (maprange_auto).
  !> changed = an object was changed.
  module subroutine scene_set_atprop_colors(s,on,apname,changed,icmap,icmap_auto,maprange,maprange_auto)
    use representations, only: reptype_atoms, reptype_bonds, atomcolor_atprop
    class(scene), intent(inout), target :: s
    logical, intent(in) :: on
    character(len=*), intent(in) :: apname
    logical, intent(out) :: changed
    integer, intent(in), optional :: icmap
    logical, intent(in), optional :: icmap_auto
    real*8, intent(in), optional :: maprange(2)
    logical, intent(in), optional :: maprange_auto

    integer :: i
    logical :: setmap

    changed = .false.
    setmap = present(icmap) .and. present(icmap_auto) .and. present(maprange) .and. present(maprange_auto)
    if (s%space /= space_real) return
    if (.not.allocated(s%rep)) return
    do i = 1, s%nrep
       if (.not.s%rep(i)%isinit .or. .not.s%rep(i)%shown) cycle
       if (s%rep(i)%type /= reptype_atoms .and. s%rep(i)%type /= reptype_bonds) cycle
       if (on .and. setmap) then
          if (s%rep(i)%atoms%color_type /= atomcolor_atprop .or. s%rep(i)%atoms%apname /= apname) cycle
          if (s%rep(i)%atoms%icmap == icmap .and. (s%rep(i)%atoms%icmap_auto .eqv. icmap_auto) .and.&
             all(s%rep(i)%atoms%maprange == maprange) .and.&
             (s%rep(i)%atoms%maprange_auto .eqv. maprange_auto)) cycle
          s%rep(i)%atoms%icmap = icmap
          s%rep(i)%atoms%icmap_auto = icmap_auto
          s%rep(i)%atoms%maprange = maprange
          s%rep(i)%atoms%maprange_auto = maprange_auto
          call s%rep(i)%atoms_atprop_colors()
       elseif (on) then
          if (s%rep(i)%atoms%color_type == atomcolor_atprop .and. s%rep(i)%atoms%apname == apname) cycle
          s%rep(i)%atoms%color_type = atomcolor_atprop
          s%rep(i)%atoms%apname = apname
          call s%rep(i)%atoms_atprop_colors()
       else
          if (s%rep(i)%atoms%color_type /= atomcolor_atprop) cycle
          s%rep(i)%atoms%color_type = 0
          call s%rep(i)%atoms%style%reset_colors(s%rep(i))
       end if
       changed = .true.
    end do
    if (changed) s%forcebuildlists = .true.

  end subroutine scene_set_atprop_colors

  !> Give this scene one of the predefined drawing styles (repstyle_*):
  !> the objects that draw the atoms and the bonds of the structure are
  !> replaced by the ones the style is made of. The objects that draw
  !> something else are kept, including the contacts (van der Waals,
  !> hydrogen bonds), the labels, the polyhedra and the unit cell. The
  !> replacements inherit the place in the object list and the view of
  !> the Display (the cell count) of the objects they replace; the rest
  !> of their settings are the defaults of the style.
  module subroutine scene_set_style(s,istyle)
    use windows, only: regenerate_window_pointers
    use representations, only: reptype_atoms, reptype_bonds, repflavor_unknown,&
       repstyle_NUM, repstyle_atomflavor, repstyle_bondflavor
    use systems, only: sys_ready, ok_system
    use display, only: rep_display
    class(scene), intent(inout), target :: s
    integer, intent(in) :: istyle

    integer :: i, id, iordatom, iordbond
    type(rep_display) :: dispatom, dispbond

    ! the objects are destroyed before the replacements are built, so do
    ! nothing at all unless the replacements can be built
    if (istyle < 1 .or. istyle > repstyle_NUM) return
    if (s%isinit == 0) return
    if (.not.ok_system(s%id,sys_ready)) return
    if (s%space /= space_real) return ! the styles are made of real-space objects

    ! out with the old: every atoms object, and the bonds objects that draw
    ! the connectivity of the structure. The first object of each kind hands
    ! its order and its view of the Display to the replacement, and the name
    ! counter of every removed flavor is cleared so that the replacements can
    ! have the plain names again
    iordatom = 0
    iordbond = 0
    do i = 1, s%nrep
       if (.not.s%rep(i)%isinit) cycle
       if (s%rep(i)%type == reptype_atoms) then
          if (iordatom == 0) then
             iordatom = s%rep(i)%iord
             dispatom = s%rep(i)%disp
          end if
       elseif (s%rep(i)%type == reptype_bonds .and. any(s%rep(i)%flavor == repstyle_bondflavor)) then
          if (iordbond == 0) then
             iordbond = s%rep(i)%iord
             dispbond = s%rep(i)%disp
          end if
       else
          cycle
       end if
       if (s%rep(i)%flavor > 0) s%icount(s%rep(i)%flavor) = 0
       call s%rep(i)%end()
    end do

    ! in with the new (they may reuse the slots just freed: the editors
    ! of the objects that are gone close, as the new objects have new
    ! uids, and lose their pointers at the end)
    if (repstyle_atomflavor(istyle) /= repflavor_unknown) then
       call s%add_representation(reptype_atoms,repstyle_atomflavor(istyle),id=id)
       if (iordatom > 0) then
          s%rep(id)%disp = dispatom
          s%rep(id)%iord = iordatom
       end if
    end if
    if (repstyle_bondflavor(istyle) /= repflavor_unknown) then
       call s%add_representation(reptype_bonds,repstyle_bondflavor(istyle),id=id)
       if (iordbond > 0) then
          s%rep(id)%disp = dispbond
          s%rep(id)%iord = iordbond
       end if
    end if
    call regenerate_window_pointers()

  end subroutine scene_set_style

  !> Reap the transient representations: end the items that were not
  !> re-armed by their producer and disarm the survivors for the next
  !> frame. The same for the whole-cell request (show_full_cell).
  module subroutine scene_reap_transient_representations(s)
    class(scene), intent(inout), target :: s

    integer :: i, n
    logical :: died

    if (s%nreptrans == 0 .and. s%nmshtrans == 0 .and. .not.s%fullcell) return

    died = .false.
    do i = 1, s%nreptrans
       if (.not.s%reptrans(i)%isinit) cycle
       if (s%reptrans(i)%armed) then
          ! disarm; the producer must re-arm next frame to keep the item
          s%reptrans(i)%armed = .false.
       else
          ! not re-armed this frame: reap (leaves a hole); if it held the
          ! vibration arrows, forget it, or a later item of the same
          ! owner and tag would be filled with arrows
          if (s%reptrans(i)%owner == s%vibarrow_owner .and. s%reptrans(i)%itag == s%vibarrow_tag) &
             s%vibarrow_owner = 0
          call s%reptrans(i)%end()
          died = .true.
       end if
    end do

    ! trim the trailing holes
    do while (s%nreptrans > 0)
       if (s%reptrans(s%nreptrans)%isinit) exit
       s%nreptrans = s%nreptrans - 1
    end do

    ! the transient meshes: the ones that were asked for are kept, in
    ! their order
    n = 0
    do i = 1, s%nmshtrans
       if (.not.s%mshtrans(i)%armed) cycle
       n = n + 1
       if (n < i) s%mshtrans(n) = s%mshtrans(i)
       s%mshtrans(n)%armed = .false.
    end do
    if (n < s%nmshtrans) died = .true.
    s%nmshtrans = n

    if (died) call transient_dirty(s)

    ! the whole cell in the vacuum directions
    if (s%fullcell) then
       if (s%fullcell_armed) then
          s%fullcell_armed = .false.
       else
          s%fullcell = .false.
          call fullcell_dirty(s)
       end if
    end if

  end subroutine scene_reap_transient_representations

  !> Draw the whole cell in the vacuum directions in this frame: the
  !> unit cell objects that cut the cell around the slab draw all of it
  !> instead (the atoms are drawn as usual), without changing the size
  !> or the center of the scene. The request ends when it is not made
  !> again in a frame, like the transient representations.
  module subroutine scene_show_full_cell(s)
    class(scene), intent(inout) :: s

    s%fullcell_armed = .true.
    if (s%fullcell) return
    s%fullcell = .true.
    call fullcell_dirty(s)

  end subroutine scene_show_full_cell

  !> Show the geometric shapes shp (in the absolute frame: Cartesian bohr,
  !> including the molecular origin molx0 for molecules) as a transient
  !> shapes representation identified by (owner,tag). The draw lists are
  !> rebuilt only if the representation is new or the list changed. A single
  !> shape is passed as (/shp/). Without shp, the representation is only
  !> kept alive for this frame with the shapes it has, and found says
  !> whether it existed (if not, the caller passes the shapes): a large
  !> list that rarely changes need not be built and compared every frame.
  !> The shapes are a preview, left out of the exported images, unless
  !> preview is false (the same in every call for one tag).
  module subroutine scene_show_transient_shapes(s,owner,tag,shp,found,preview)
    use representations, only: reptype_shapes, repflavor_shapes, shape_differs
    class(scene), intent(inout), target :: s
    integer*8, intent(in) :: owner
    integer, intent(in) :: tag
    type(rep_shape), intent(in), optional :: shp(:)
    logical, intent(out), optional :: found
    logical, intent(in), optional :: preview

    integer :: id, i, n
    logical :: found_, changed

    id = transient_slot(s,owner,tag,reptype_shapes,repflavor_shapes,found_)
    if (present(found)) found = (id > 0 .and. found_)
    if (id <= 0) return
    s%reptrans(id)%preview = .true.
    if (present(preview)) s%reptrans(id)%preview = preview
    if (.not.present(shp)) return
    n = size(shp,1)

    associate (sh => s%reptrans(id)%shapes)
      ! change detection for an existing slot (a new/retagged one is already dirty)
      if (found_) then
         changed = (sh%nshape /= n)
         if (.not.changed) then
            do i = 1, n
               changed = shape_differs(sh%shape(i),shp(i))
               if (changed) exit
            end do
         end if
         if (.not.changed) return
         call transient_dirty(s)
      end if

      if (allocated(sh%shape)) then
         if (size(sh%shape,1) < n) deallocate(sh%shape)
      end if
      if (.not.allocated(sh%shape)) allocate(sh%shape(max(n,1)))
      sh%shape(1:n) = shp
      sh%nshape = n
    end associate

  end subroutine scene_show_transient_shapes

  !> Show the triangle mesh as a transient object identified by
  !> (owner,tag). The mesh is in the frame of the scene (Cartesian
  !> bohr, as the atoms of the cell: without the molecular origin
  !> molx0 that the shapes of show_transient_shapes have), with its
  !> colors and opacity. Without mesh, the one the scene has is only
  !> kept for this frame, and found says whether there was one: the
  !> caller passes the mesh if there was not, or whenever it changes
  !> (it is not compared with the one in the scene). A scene in
  !> reciprocal space takes none.
  module subroutine scene_show_transient_mesh(s,owner,tag,mesh,found)
    class(scene), intent(inout), target :: s
    integer*8, intent(in) :: owner
    integer, intent(in) :: tag
    type(dl_mesh), intent(in), optional :: mesh
    logical, intent(out), optional :: found

    integer :: i, id
    type(scene_transmesh), allocatable :: aux(:)

    if (present(found)) found = .false.
    if (s%space == space_recip) return

    id = 0
    do i = 1, s%nmshtrans
       if (s%mshtrans(i)%owner == owner .and. s%mshtrans(i)%itag == tag) then
          id = i
          exit
       end if
    end do
    if (present(found)) found = (id > 0)
    if (id > 0) s%mshtrans(id)%armed = .true.
    if (.not.present(mesh)) return

    if (id == 0) then
       if (.not.allocated(s%mshtrans)) then
          allocate(s%mshtrans(4))
       elseif (s%nmshtrans == size(s%mshtrans,1)) then
          allocate(aux(2*s%nmshtrans))
          aux(1:s%nmshtrans) = s%mshtrans
          call move_alloc(aux,s%mshtrans)
       end if
       s%nmshtrans = s%nmshtrans + 1
       id = s%nmshtrans
       s%mshtrans(id)%owner = owner
       s%mshtrans(id)%itag = tag
       s%mshtrans(id)%armed = .true.
    end if
    s%mshtrans(id)%mesh = mesh
    call transient_dirty(s)

  end subroutine scene_show_transient_mesh

  !> Show the vibration displacement arrows for the mode currently selected
  !> in the scene (iqpt_selected/ifreq_selected) as a transient shapes object
  !> identified by (owner,tag): one arrow on every drawn atom image, from its
  !> equilibrium position along the atom's displacement, with the length and
  !> style the scene carries. This only arms the slot and forces a build if
  !> the mode, the phase or the arrow style changed; the list itself is
  !> regenerated by the build (vibarrow_refresh), once per build.
  module subroutine scene_show_transient_vibarrows(s,owner,tag)
    use representations, only: reptype_shapes, repflavor_shapes, shape_differs
    class(scene), intent(inout), target :: s
    integer*8, intent(in) :: owner
    integer, intent(in) :: tag

    integer :: id
    logical :: found, changed

    ! arm the slot (a new or retagged one has already forced a build)
    id = transient_slot(s,owner,tag,reptype_shapes,repflavor_shapes,found)
    if (id <= 0) return
    s%vibarrow_owner = owner
    s%vibarrow_tag = tag
    if (.not.found) return

    ! rebuild if what the list was generated from changed
    changed = (s%iqpt_selected /= s%vibarrow_geniqpt)
    changed = changed .or. (s%ifreq_selected /= s%vibarrow_genifreq)
    changed = changed .or. (abs(vibarrow_phase(s) - s%vibarrow_genphase) > 1d-10)
    changed = changed .or. (abs(s%vibarrow_length - s%vibarrow_genlength) > 1d-10)
    changed = changed .or. shape_differs(s%vibarrow,s%vibarrow_gen)
    if (changed) call transient_dirty(s)

  end subroutine scene_show_transient_vibarrows

  !> Show a transient screen-anchored text label at viewport-fraction
  !> position winpos with color rgb and size scale. The label is identified
  !> by (owner,tag), so a producer can show several labels at once by using
  !> different tags.
  module subroutine scene_show_transient_text(s,owner,tag,str,rgb,winpos,scale)
    use representations, only: reptype_text, repflavor_text, textpos_screen, text_item,&
       text_append
    class(scene), intent(inout), target :: s
    integer*8, intent(in) :: owner
    integer, intent(in) :: tag
    character(len=*), intent(in) :: str
    real(c_float), intent(in) :: rgb(3)
    real*8, intent(in) :: winpos(2)
    real*8, intent(in) :: scale

    integer :: id
    logical :: found, changed

    id = transient_slot(s,owner,tag,reptype_text,repflavor_text,found)
    if (id <= 0) return
    if (s%reptrans(id)%text%ntext < 1) call text_append(s%reptrans(id)%text,text_item())

    associate (t => s%reptrans(id)%text%t(1))
      if (found) then
         ! reused item: skip the stamping if the content is unchanged;
         ! otherwise force a list rebuild, because the text vertices are
         ! built in build_lists (a fresh item already triggered one)
         changed = .not.allocated(t%str)
         if (.not.changed) changed = (t%str /= str) .or. any(t%rgb /= rgb) .or.&
            any(t%winpos /= winpos) .or. (t%scale /= scale)
         if (.not.changed) return
         call transient_dirty(s)
      end if
      t%placement = textpos_screen
      t%winpos = winpos
      t%scale = scale
      t%scalewithzoom = .false.
      t%infront = .true.
      t%str = str
      t%rgb = rgb
    end associate

  end subroutine scene_show_transient_text

  !> Show the symmetry elements of the nop symmetry operations iop as a
  !> transient representation. The operations are indexed as in
  !> struct_report_symxyz (crystals) or in the point-group operation list
  !> (molecules); their elements are calculated, and clipped to the displayed
  !> cells, when the draw lists are built.
  module subroutine scene_show_transient_symelems(s,owner,tag,nop,iop)
    use representations, only: reptype_symelem, repflavor_symelem
    class(scene), intent(inout), target :: s
    integer*8, intent(in) :: owner
    integer, intent(in) :: tag
    integer, intent(in) :: nop
    integer, intent(in) :: iop(nop)

    integer :: id
    logical :: found

    ! nothing to show
    if (nop <= 0) return

    id = transient_slot(s,owner,tag,reptype_symelem,repflavor_symelem,found)
    if (id <= 0) return
    s%reptrans(id)%preview = .true.

    associate (se => s%reptrans(id)%symelem)
      ! (re)build the operation list if the item is new or the count changed
      if (.not.found .or. se%style%nop /= nop) then
         if (allocated(se%style%iop)) deallocate(se%style%iop)
         allocate(se%style%iop(nop))
         se%style%nop = nop
         se%style%isinit = .true.
         if (found) call transient_dirty(s) ! a new/retagged item is already dirty
      end if

      ! the operation list is refreshed on every call so the set tracks the
      ! system; size and cen are stamped in build_lists
      se%style%iop = iop
    end associate

  end subroutine scene_show_transient_symelems

  !> Show a transient isosurface representation, identified by
  !> (owner,tag). Unlike the other transient producers, the content is
  !> not configured here: the slot index is returned in id (0 = could
  !> not be created) and found says whether the slot already existed,
  !> so the producer window configures and updates the r%iso options
  !> directly. Calling this every frame keeps the item alive; the
  !> cached samples and meshes in the slot survive with it.
  module subroutine scene_show_transient_iso(s,owner,tag,id,found)
    use representations, only: reptype_isosurface, repflavor_isosurface
    class(scene), intent(inout), target :: s
    integer*8, intent(in) :: owner
    integer, intent(in) :: tag
    integer, intent(out) :: id
    logical, intent(out) :: found

    id = transient_slot(s,owner,tag,reptype_isosurface,repflavor_isosurface,found)

  end subroutine scene_show_transient_iso

  !> Show the coordination polyhedra centered on the atoms of the species
  !> flagged in isc, with vertices on the atoms of the species flagged in
  !> isv, at a distance between rmin and rmax (bohr), as a transient
  !> representation identified by (owner,tag). Both masks run over the
  !> species of the system. ihighlight is the non-equivalent atom whose polyhedra are
  !> drawn in the highlight color (0 or absent = none).
  module subroutine scene_show_transient_polyhedra(s,owner,tag,isc,isv,rmin,rmax,ihighlight)
    use representations, only: reptype_polyhedra, repflavor_polyhedra_basic
    use systems, only: sys, atlisttype_species
    class(scene), intent(inout), target :: s
    integer*8, intent(in) :: owner
    integer, intent(in) :: tag
    logical, intent(in) :: isc(:)
    logical, intent(in) :: isv(:)
    real*8, intent(in) :: rmin
    real*8, intent(in) :: rmax
    integer, intent(in), optional :: ihighlight

    integer :: id, nspc, ihl, i
    logical :: found, changed

    ! the masks must cover the species of the system this scene shows, and
    ! there is nothing to draw unless both ends of the polyhedra are chosen
    if (s%id <= 0) return
    nspc = sys(s%id)%c%nspc
    if (size(isc,1) /= nspc .or. size(isv,1) /= nspc) return
    if (.not.any(isc) .or. .not.any(isv)) return

    id = transient_slot(s,owner,tag,reptype_polyhedra,repflavor_polyhedra_basic,found)
    if (id <= 0) return

    ! static configuration, stamped when the item is (re)created: the
    ! polyhedra alone, over the atoms the scene draws already
    if (.not.found) s%reptrans(id)%poly%showcorners = .false.

    associate (d => s%reptrans(id)%poly%style)
      ! the centers are enumerated by species, one entry per species
      changed = .not.d%isinit .or. d%type /= atlisttype_species .or. d%ntype /= nspc
      if (changed) then
         d%type = atlisttype_species
         call d%alloc(nspc,nspc)
      end if

      ! the centers, corners and distance window asked for; a fresh or
      ! retagged item is dirty already, an existing one only if they moved
      if (.not.changed) changed = any(d%shown .neqv. isc) .or.&
         any(d%dmin /= rmin) .or. any(d%dmax /= rmax)
      if (.not.changed) then
         do i = 1, d%ntype
            if (any(d%corner(:,i) .neqv. isv)) then
               changed = .true.
               exit
            end if
         end do
      end if
      if (changed) then
         d%shown = isc
         do i = 1, d%ntype
            d%corner(:,i) = isv
         end do
         d%dmin = rmin
         d%dmax = rmax
         if (found) call transient_dirty(s)
      end if
    end associate

    ! the center whose polyhedra are picked out of the rest
    ihl = 0
    if (present(ihighlight)) ihl = ihighlight
    if (s%reptrans(id)%poly%ihighlight /= ihl) then
       s%reptrans(id)%poly%ihighlight = ihl
       if (found) call transient_dirty(s)
    end if

  end subroutine scene_show_transient_polyhedra

  !> Show the lattice points (lattice: replat_*) as a transient lattice
  !> vectors representation identified by (owner,tag), with margin
  !> cells added on each side of the region drawn. The draw lists are
  !> rebuilt only when the options change.
  module subroutine scene_show_transient_latvec(s,owner,tag,lattice,margin)
    use representations, only: reptype_latvec, repflavor_latvec
    class(scene), intent(inout), target :: s
    integer*8, intent(in) :: owner
    integer, intent(in) :: tag
    integer, intent(in) :: lattice
    integer, intent(in) :: margin

    integer :: id
    logical :: found

    id = transient_slot(s,owner,tag,reptype_latvec,repflavor_latvec,found)
    if (id <= 0) return
    s%reptrans(id)%preview = .true.

    associate (r => s%reptrans(id)%lv)
      if (r%lattice /= lattice .or. r%margin /= margin) then
         r%lattice = lattice
         r%margin = margin
         if (found) call transient_dirty(s) ! a new/retagged item is already dirty
      end if
    end associate

  end subroutine scene_show_transient_latvec

  !> Draw the atoms of the system as spheres of radius rad (bohr), one
  !> entry per non-equivalent atom, as a transient representation
  !> identified by (owner,tag).
  module subroutine scene_show_transient_spacefill(s,owner,tag,rad)
    use representations, only: reptype_atoms, repflavor_atoms_basic
    use systems, only: sys, atlisttype_nneq
    class(scene), intent(inout), target :: s
    integer*8, intent(in) :: owner
    integer, intent(in) :: tag
    real*8, intent(in) :: rad(:)

    integer :: id, nneq
    logical :: found, changed

    ! the radii must cover the non-equivalent atoms of the system this
    ! scene shows
    if (s%id <= 0) return
    nneq = sys(s%id)%c%nneq
    if (size(rad,1) /= nneq) return

    id = transient_slot(s,owner,tag,reptype_atoms,repflavor_atoms_basic,found)
    if (id <= 0) return

    ! static configuration, stamped when the item is (re)created: the
    ! atom set the packing was measured over, ignoring the Display
    if (.not.found) s%reptrans(id)%disp%ignoresel = .true.

    associate (d => s%reptrans(id)%atoms%style)
      ! one entry per non-equivalent atom: the nearest-neighbor radii are
      ! not a function of the species
      changed = .not.d%isinit .or. d%type /= atlisttype_nneq .or. d%ntype /= nneq
      if (changed) then
         d%type = atlisttype_nneq
         call d%reset(s%reptrans(id))
      end if

      ! the radii asked for; a fresh or retagged item is dirty already, an
      ! existing one only if they changed
      if (.not.changed) changed = any(d%rad /= rad)
      if (changed) then
         d%rad = rad
         if (found) call transient_dirty(s)
      end if
    end associate

  end subroutine scene_show_transient_spacefill

  !> Draw another system (the guest, in slot isys) in this scene as a
  !> transient guest object identified by (owner,tag): its atoms and
  !> its bonds, placed at x' = rot x + trans, with x and x' the
  !> Cartesian coordinates (bohr) that the structures of the guest and
  !> of the system of this scene give (in a molecule, from the origin
  !> of the molecule, not of its cell). The look of the guest: its
  !> colors are mixed with this much (mix, from 0 to 1) of color rgb,
  !> the opacity of its atoms is alpha, the radii of its atoms and
  !> bonds are scaled by radscale and bondscale, and its hydrogens are
  !> not drawn if hideh. A look not given is the default (the guest as
  !> it would be drawn in its own view). With pairs, a guest crystal
  !> is drawn where this scene shows its own crystal: pairs(:,i) is
  !> the atom of the guest (atom of its cell, lattice vector) that
  !> goes with atom i of the cell of the host, and the guest atoms
  !> drawn are those that go with the atoms shown; for another image of
  !> a host atom, if the host cell is not a lattice vector of the
  !> guest, the guest atom is the one nearest to where the pair moves,
  !> if closer than pairtol (bohr). This is for a
  !> placement that takes the lattice of the guest onto the lattice of
  !> the host (rot is then any matrix: the guest is strained). Nothing
  !> is drawn if the guest is not ready.
  module subroutine scene_show_transient_guest(s,owner,tag,isys,rot,trans,rgb,mix,alpha,radscale,&
     bondscale,hideh,pairs,pairtol)
    use representations, only: reptype_guest, repflavor_guest, rep_guest
    use systems, only: sysc, sys_ready, ok_system
    class(scene), intent(inout), target :: s
    integer*8, intent(in) :: owner
    integer, intent(in) :: tag
    integer, intent(in) :: isys
    real*8, intent(in) :: rot(3,3), trans(3)
    real(c_float), intent(in), optional :: rgb(3), mix, alpha
    real*8, intent(in), optional :: radscale, bondscale
    logical, intent(in), optional :: hideh
    integer, intent(in), optional :: pairs(:,:)
    real*8, intent(in), optional :: pairtol

    integer :: id
    logical :: found, changed
    type(rep_guest) :: g0

    if (s%id <= 0) return
    if (.not.ok_system(isys,sys_ready)) return

    id = transient_slot(s,owner,tag,reptype_guest,repflavor_guest,found)
    if (id <= 0) return

    ! what was asked for (g0: the placement and the look)
    g0%rot = rot
    g0%trans = trans
    if (present(rgb)) g0%rgb = rgb
    if (present(mix)) g0%mix = mix
    if (present(alpha)) g0%alpha = alpha
    if (present(radscale)) g0%radscale = radscale
    if (present(bondscale)) g0%bondscale = bondscale
    if (present(hideh)) g0%hideh = hideh
    if (present(pairs)) g0%pairs = pairs
    if (present(pairtol)) g0%pairtol = pairtol

    associate (r => s%reptrans(id), g => s%reptrans(id)%guest)
      ! the guest system: the styles and the Display of a fresh or
      ! retagged item, or of an item that had another guest, are made
      ! again for this one (the styles, by the build)
      changed = .not.found .or. r%id /= isys .or. g%sysuid /= sysc(isys)%uid
      if (changed) call r%guest_set_system(isys)

      ! the placement and the look; a fresh or retagged item is dirty
      ! already, an existing one only if something changed
      if (.not.changed) changed = any(g%rot /= g0%rot) .or. any(g%trans /= g0%trans) .or.&
         any(g%rgb /= g0%rgb) .or. g%mix /= g0%mix .or. g%alpha /= g0%alpha .or.&
         g%radscale /= g0%radscale .or. g%bondscale /= g0%bondscale .or. (g%hideh .neqv. g0%hideh) .or.&
         (allocated(g%pairs) .neqv. allocated(g0%pairs)) .or. g%pairtol /= g0%pairtol
      if (.not.changed .and. allocated(g0%pairs)) then
         changed = any(shape(g%pairs) /= shape(g0%pairs))
         if (.not.changed) changed = any(g%pairs /= g0%pairs)
      end if
      g%rot = g0%rot
      g%trans = g0%trans
      g%rgb = g0%rgb
      g%mix = g0%mix
      g%alpha = g0%alpha
      g%radscale = g0%radscale
      g%bondscale = g0%bondscale
      g%hideh = g0%hideh
      g%pairtol = g0%pairtol
      if (allocated(g%pairs)) deallocate(g%pairs)
      if (allocated(g0%pairs)) call move_alloc(g0%pairs,g%pairs)
      if (changed .and. found) call transient_dirty(s)
    end associate

  end subroutine scene_show_transient_guest

  !> Make the transient guest object (owner,tag) of scene s an object
  !> of the scene (in the object list), with name name, the same guest,
  !> placement and look, and placed saying how the placement was made
  !> (for its editor). Its pairs, if any, are for the structures the
  !> host and the guest have now (their geometry revisions are kept
  !> with them). Returns the slot of
  !> the new object in id (0 = none: no such transient guest, or its
  !> guest is gone). The transient stays: its owner stops drawing it.
  module subroutine scene_keep_transient_guest(s,owner,tag,name,placed,id)
    use representations, only: reptype_guest, repflavor_guest
    use systems, only: sysc
    class(scene), intent(inout), target :: s
    integer*8, intent(in) :: owner
    integer, intent(in) :: tag
    character(len=*), intent(in) :: name, placed
    integer, intent(out) :: id

    integer :: i, it

    id = 0
    it = 0
    do i = 1, s%nreptrans
       if (.not.s%reptrans(i)%isinit .or. s%reptrans(i)%type /= reptype_guest) cycle
       if (s%reptrans(i)%owner /= owner .or. s%reptrans(i)%itag /= tag) cycle
       it = i
       exit
    end do
    if (it == 0) return
    if (.not.s%reptrans(it)%guest_ok()) return

    ! (adding the object may move the lists of objects)
    call s%add_representation(reptype_guest,repflavor_guest,id)
    if (id <= 0) return
    call s%rep(id)%guest_set_system(s%reptrans(it)%id)
    s%rep(id)%guest = s%reptrans(it)%guest
    s%rep(id)%guest%placed = placed
    if (allocated(s%rep(id)%guest%pairs)) then
       s%rep(id)%guest%revh = sysc(s%id)%rev_geometry
       s%rep(id)%guest%revg = sysc(s%rep(id)%id)%rev_geometry
    end if
    s%rep(id)%name = name
    call s%rep(id)%update()

  end subroutine scene_keep_transient_guest

  !> True if a guest system drawn in this scene changed after the draw
  !> lists were built, in a way that needs them built again (the scene
  !> only follows the changes of its own system otherwise).
  module function scene_guests_stale(s) result(stale)
    use representations, only: reptype_guest
    use systems, only: sysc
    class(scene), intent(in) :: s
    logical :: stale

    integer :: i

    stale = .false.
    do i = 1, s%nrep
       stale = stale_one(s%rep(i),.true.)
       if (stale) return
    end do
    do i = 1, s%nreptrans
       stale = stale_one(s%reptrans(i),.false.)
       if (stale) return
    end do

  contains
    ! r is a guest that needs a new build: drawn in the last build and
    ! its system is gone, or its system changed since (if checkshown,
    ! only when it is shown)
    function stale_one(r,checkshown)
      type(representation), intent(in) :: r
      logical, intent(in) :: checkshown
      logical :: stale_one

      stale_one = .false.
      if (r%type /= reptype_guest) return
      if (.not.r%guest_ok()) then
         stale_one = r%guest%drawn
      elseif (r%shown .or. .not.checkshown) then
         stale_one = (s%timelastbuild < sysc(r%id)%timelastchange_buildlists)
      end if

    end function stale_one
  end function scene_guests_stale

  !> The map from the local coordinates x (scene frame, bohr) of a
  !> window-anchored overlay item at the window position winpos (with
  !> scalewithzoom, see dl_string_over) to the NDC of the render buffer
  !> of scene s: ndc = o + m x. As the overlay shaders do (isanchored).
  module subroutine scene_overlay_map(s,winpos,scalewithzoom,o,m)
    class(scene), intent(inout), target :: s
    real*8, intent(in) :: winpos(2)
    logical, intent(in) :: scalewithzoom
    real*8, intent(out) :: o(2), m(2,3)

    real(c_float) :: projover(4,4), vw(4,4), overf, of(2)

    call ortho_projection(s,projover,symz=.true.)
    call overlay_anchor(s,real(winpos,c_float),scalewithzoom,projover,of,overf)
    o = real(of,8)
    vw = matmul(s%view,s%world)
    m = real(matmul(projover(1:2,1:3),vw(1:3,1:3)) * overf,8)

  end subroutine scene_overlay_map

  !> The on-screen box of item item of the text representation with
  !> unique identifier uid (the repuid/item tags of its string), in the NDC of the
  !> render buffer: corners bmin and bmax, and the anchor anc the text is
  !> tied to (before its offset). ok = .false. if the item is not drawn
  !> (hidden, empty, an unset anchor) or not rendered yet. The glyphs are
  !> those of the last render; the vibration displacement is not
  !> included.
  module subroutine scene_text_box(s,uid,item,ok,bmin,bmax,anc)
    use param, only: bohrtoa
    class(scene), intent(inout), target :: s
    integer*8, intent(in) :: uid
    integer, intent(in) :: item
    logical, intent(out) :: ok
    real(c_float), intent(out) :: bmin(2), bmax(2), anc(2)

    integer :: i, n0, n
    real(c_float) :: vw(4,4), x4(4), c4(4), c0(2)
    real*8 :: o(2), m(2,3)

    ok = .false.
    bmin = 0._c_float
    bmax = 0._c_float
    anc = 0._c_float
    if (uid <= 0 .or. item <= 0) return

    ! a world-anchored string: its anchor projected as in the text shader,
    ! plus the cached glyph offsets
    do i = 1, s%obj%nstring
       if (s%obj%string(i)%repuid /= uid .or. s%obj%string(i)%item /= item) cycle
       if (.not.s%gl%text_valid .or. .not.allocated(s%gl%text_count)) return
       if (i > size(s%gl%text_count,1)) return
       n0 = s%gl%text_first(i)
       n = s%gl%text_count(i)
       if (n <= 0) return
       vw = matmul(s%view,s%world)
       x4 = matmul(vw,(/s%obj%string(i)%x,1._c_float/))
       c4 = matmul(s%projection,x4)
       anc = c4(1:2) / max(c4(4),1e-4_c_float)
       x4(1:2) = x4(1:2) + s%obj%string(i)%offset(1:2) / real(bohrtoa,c_float)
       c4 = matmul(s%projection,x4)
       c0 = c4(1:2) / max(c4(4),1e-4_c_float)
       bmin = c0 + minval(s%gl%packtext(7:8,n0+1:n0+n),2)
       bmax = c0 + maxval(s%gl%packtext(7:8,n0+1:n0+n),2)
       ok = .true.
       return
    end do

    ! an overlay string: at its window position, with the glyph extent of
    ! its last render
    do i = 1, s%obj%nstringover
       if (s%obj%stringover(i)%repuid /= uid .or. s%obj%stringover(i)%item /= item) cycle
       if (.not.allocated(s%gl%textover_ext)) return
       if (i > size(s%gl%textover_ext,2)) return
       ! the anchor: the window position, plus the local position of the
       ! string (an axis label sits at its arrow tip)
       call s%overlay_map(real(s%obj%stringover(i)%winpos,8),s%obj%stringover(i)%scalewithzoom,o,m)
       anc = real(o + matmul(m,real(s%obj%stringover(i)%x,8)),c_float)
       bmin = anc + s%gl%textover_ext(1:2,i)
       bmax = anc + s%gl%textover_ext(3:4,i)
       ok = all(bmax > bmin)
       return
    end do

  end subroutine scene_text_box

  !xx! private procedures: transient representations

  !> Regenerate the list of vibration displacement arrows in the transient
  !> shapes object that holds them, if there is one. Called by the scene
  !> build, before the draw lists are made, so the arrows are generated
  !> exactly once per build.
  subroutine vibarrow_refresh(s)
    use representations, only: reptype_shapes, vibration_arrow_shapes
    class(scene), intent(inout), target :: s

    integer :: i, id

    if (s%vibarrow_owner == 0) return

    ! find the slot (it is gone if the owner stopped arming it)
    id = 0
    do i = 1, s%nreptrans
       if (.not.s%reptrans(i)%isinit) cycle
       if (s%reptrans(i)%owner == s%vibarrow_owner .and. s%reptrans(i)%itag == s%vibarrow_tag .and.&
          s%reptrans(i)%type == reptype_shapes) then
          id = i
          exit
       end if
    end do
    if (id == 0) then
       s%vibarrow_owner = 0
       return
    end if

    ! generate the arrows straight into the slot's (grow-only) shape list
    s%vibarrow_geniqpt = s%iqpt_selected
    s%vibarrow_genifreq = s%ifreq_selected
    s%vibarrow_genphase = vibarrow_phase(s)
    s%vibarrow_genlength = s%vibarrow_length
    s%vibarrow_gen = s%vibarrow
    call vibration_arrow_shapes(s%id,s%disp,s%iqpt_selected,s%ifreq_selected,&
       s%vibarrow_genphase,s%vibarrow_length,s%vibarrow,s%reptrans(id)%shapes%nshape,&
       s%reptrans(id)%shapes%shape)
    s%reptrans(id)%shapes%isel = 0

  end subroutine vibarrow_refresh

  !> Animation phase the vibration arrows are drawn at (units of pi/2):
  !> the manual phase when the animation is manual, reversed (+2) if the
  !> manual amplitude is negative; zero otherwise (the phase at which the
  !> automatic animation starts).
  function vibarrow_phase(s) result(phase)
    class(scene), intent(in) :: s
    real*8 :: phase

    phase = 0d0
    if (s%animation == 1) then
       phase = s%anim_phase
       if (s%anim_amplitude < 0d0) phase = phase + 2d0
    end if

  end function vibarrow_phase

  !> The whole-cell request of scene s started or ended: rebuild the
  !> lists if there is a vacuum direction.
  subroutine fullcell_dirty(s)
    use systems, only: sys, sys_init, ok_system
    use crystalmod, only: iperiod_vacthr
    class(scene), intent(inout) :: s

    if (s%space /= space_real) return
    if (.not.ok_system(s%id,sys_init)) return
    if (sys(s%id)%c%ismolecule) return
    if (.not.any(sys(s%id)%c%vaclength > iperiod_vacthr)) return
    call transient_dirty(s)

  end subroutine fullcell_dirty

  !> Mark the scene as dirty after a transient-representation change:
  !> force a rebuild of the draw lists and post a re-render event.
  subroutine transient_dirty(s)
    use systems, only: sysc, lastchange_render
    class(scene), intent(inout) :: s

    s%forcebuildlists = .true.
    if (s%id > 0) call sysc(s%id)%post_event(lastchange_render)

  end subroutine transient_dirty

  !> Claim a transient representation slot for item (owner,itag) with
  !> representation type itype and the given flavor: reuse the first free
  !> slot or grow the list, initialize the representation, stamp the
  !> identity, arm it, and trigger a rebuild + re-render. Returns the slot
  !> id of a valid, initialized representation, or 0 if the representation
  !> could not be initialized. A throwaway name counter is used so the
  !> scene's user-representation counters are untouched.
  function transient_claim(s,owner,itag,itype,flavor) result(id)
    use representations, only: repflavor_NUM
    class(scene), intent(inout) :: s
    integer*8, intent(in) :: owner
    integer, intent(in) :: itag
    integer, intent(in) :: itype
    integer, intent(in) :: flavor
    integer :: id

    type(representation), allocatable :: aux(:)
    integer :: i, dummycount(0:repflavor_NUM)

    ! reuse the first free slot (a hole left by the reaper), or grow the list
    id = 0
    do i = 1, s%nreptrans
       if (.not.s%reptrans(i)%isinit) then
          id = i
          exit
       end if
    end do
    if (id == 0) then
       s%nreptrans = s%nreptrans + 1
       if (.not.allocated(s%reptrans)) allocate(s%reptrans(4))
       if (s%nreptrans > size(s%reptrans,1)) then
          allocate(aux(2*s%nreptrans))
          aux(1:size(s%reptrans,1)) = s%reptrans
          call move_alloc(aux,s%reptrans)
       end if
       id = s%nreptrans
    end if

    ! initialize the representation; on failure, leave the slot as a hole
    dummycount = 0
    call s%reptrans(id)%init(s%id,itype,flavor,dummycount)
    if (.not.s%reptrans(id)%isinit) then
       id = 0
       return
    end if

    ! stamp the transient identity, arm, and trigger a rebuild + re-render
    s%reptrans(id)%owner = owner
    s%reptrans(id)%itag = itag
    s%reptrans(id)%armed = .true.
    call transient_dirty(s)

  end function transient_claim

  !> Find the transient representation identified by (owner,itag) with
  !> representation type itype and arm it (found=.true.). Otherwise,
  !> retag an unarmed item of the same owner and type if there is one,
  !> or claim a fresh slot; both count as found=.false. Returns the
  !> slot id of a valid, initialized representation, or 0 if a fresh
  !> slot could not be initialized or the kind belongs to the other
  !> space (real/reciprocal) than the scene.
  function transient_slot(s,owner,itag,itype,flavor,found) result(id)
    use representations, only: reptype_is_recip
    class(scene), intent(inout) :: s
    integer*8, intent(in) :: owner
    integer, intent(in) :: itag
    integer, intent(in) :: itype
    integer, intent(in) :: flavor
    logical, intent(out), optional :: found
    integer :: id

    integer :: i, ifree, ihole

    ! single pass: arm and return the item if it exists; otherwise remember
    ! the first retag candidate (an unarmed item of the same owner, type and
    ! flavor) and whether the reaper left a hole we could claim instead. The
    ! flavor has to match: it is stamped at init and carries the display
    ! defaults of the item, so retagging across flavors would hand the
    ! producer a slot configured for something else
    if (present(found)) found = .false.
    id = 0
    ! an object of the other space is never in this scene
    if (reptype_is_recip(itype) .neqv. (s%space == space_recip)) return
    ifree = 0
    ihole = 0
    do i = 1, s%nreptrans
       if (.not.s%reptrans(i)%isinit) then
          if (ihole == 0) ihole = i
          cycle
       end if
       if (s%reptrans(i)%owner /= owner .or. s%reptrans(i)%type /= itype) cycle
       if (s%reptrans(i)%itag == itag) then
          s%reptrans(i)%armed = .true.
          if (present(found)) found = .true.
          id = i
          return
       end if
       if (ifree == 0 .and. .not.s%reptrans(i)%armed .and. s%reptrans(i)%flavor == flavor) ifree = i
    end do

    ! a hole costs nothing, so prefer it: retagging discards the contents of a
    ! live item, and a window that alternates two tags would evict one of them
    ! on every frame the other appears
    if (ifree > 0 .and. ihole == 0) then
       ! retag the candidate
       s%reptrans(ifree)%itag = itag
       s%reptrans(ifree)%armed = .true.
       call transient_dirty(s)
       id = ifree
    else
       ! claim a fresh slot
       id = transient_claim(s,owner,itag,itype,flavor)
    end if

    ! a new or retagged item is in the exported images unless its producer says otherwise
    if (id > 0) s%reptrans(id)%preview = .false.

  end function transient_slot

  !xx! private procedures: low-level draws

  !> Preparation for scene_render and scene_render_pick: create the GL
  !> buffers on first use, (re)build the draw lists if needed, copy
  !> the camera from the most recently moved member of the locking
  !> group, and reset the camera if required. If nopreviews, the draw
  !> lists are built without the transient previews, if there are any.
  subroutine scene_render_prepare(s,nopreviews)
    use systems, only: sysc, nsys
    use utils, only: translate
    use interfaces_glfw, only: glfwGetTime
    class(scene), intent(inout), target :: s
    logical, intent(in), optional :: nopreviews

    integer :: i, ifound
    real*8 :: time
    real(c_float) :: rotw(4,4)
    logical :: hide

    ! create this scene's GL instance buffers on first render
    if (.not.s%gl%isinit) call s%gl%init()

    ! build the draw lists if not done already, if a rebuild is forced or
    ! if they have previews to leave out
    hide = .false.
    if (present(nopreviews)) hide = nopreviews .and. s%nreptrans > 0
    if (hide) hide = any(s%reptrans(1:s%nreptrans)%isinit .and. s%reptrans(1:s%nreptrans)%preview)
    if (s%isinit == 1 .or. .not.allocated(s%obj%sph) .or. s%forcebuildlists .or. hide) &
       call s%build_lists(nopreviews=hide)

    ! if the camera is locked, copy the camera parameters from the member
    ! of the locking group who was moved last
    if (s%lockedcam /= 0) then
       ifound = 0
       time = s%timelastcamchange
       do i = 1, nsys
          if (sysc(i)%sc%lockedcam == s%lockedcam .and. sysc(i)%sc%timelastcamchange > time) then
             ifound = i
             time = sysc(i)%sc%timelastcamchange
          end if
       end do
       if (ifound > 0) call s%cam_copy(sysc(ifound)%sc)
    end if

    ! if necessary, reset the camera
    if (s%forceresetcam) call s%reset()

    ! the camera of a loaded scene file, over the first reset (which
    ! would undo it if it came before)
    if (allocated(s%campending) .and. s%iscaminit) then
       call s%cam_put(s%campending)
       deallocate(s%campending)
    end if

    ! the orientation of the scene of the other space, about this
    ! scene's center (the zoom and the pan are this scene's own)
    if (allocated(s%rotpending) .and. s%iscaminit) then
       rotw = eye4
       rotw(1:3,1:3) = s%rotpending
       s%world = eye4
       call translate(s%world,s%scenecenter)
       s%world = matmul(s%world,rotw)
       call translate(s%world,-s%scenecenter)
       deallocate(s%rotpending)
       s%timelastcamchange = glfwGetTime()
    end if

  end subroutine scene_render_prepare

  !> Pack one sphere instance into column col of an instance buffer (layout
  !> must match the sphinstVAO attribute offsets set in glbuffers_init).
  subroutine sphere_pack(col,x,r,rgba,border,bcol,xdelta,ridx,occ,occempty,piecum,piergb,rim)
    use shapes, only: sph_inst_nf
    real(c_float), intent(out) :: col(sph_inst_nf)
    real(c_float), intent(in) :: x(3), r, rgba(4), border, bcol(3)
    complex(c_float_complex), intent(in) :: xdelta(3)
    real(c_float), intent(in) :: ridx(4)
    real(c_float), intent(in) :: occ
    real(c_float), intent(in) :: occempty(3)
    real(c_float), intent(in), optional :: piecum(3)   ! mixed-site sector boundaries
    real(c_float), intent(in), optional :: piergb(3,3) ! mixed-site sector colors
    logical, intent(in), optional :: rim ! translucent volume: opacity growing toward the rim

    col(1:3) = x
    col(4) = r
    col(5:8) = rgba
    col(9) = border
    col(10:12) = bcol
    col(13:15) = real(xdelta,c_float)
    col(16:18) = real(aimag(xdelta),c_float)
    col(19:22) = ridx
    col(23) = occ
    col(24:26) = occempty
    ! mixed-site pie extras (absent for overlays/single-occupant spheres)
    if (present(piecum)) then
       col(27:29) = piecum
    else
       col(27:29) = 1._c_float
    end if
    if (present(piergb)) then
       col(30:32) = piergb(:,1)
       col(33:35) = piergb(:,2)
       col(36:38) = piergb(:,3)
    else
       col(30:38) = 0._c_float
    end if
    col(39) = 0._c_float
    if (present(rim)) then
       if (rim) col(39) = 1._c_float
    end if

  end subroutine sphere_pack

  !> Pack one cylinder instance into column col of an instance buffer (layout
  !> must match the cylinstVAO attribute offsets set in glbuffers_init).
  !> x1/x2 are the equilibrium endpoints; xd1/xd2 the vibration deltas.
  subroutine cyl_pack(col,x1,x2,r,rgba,border,bcol,delta,outward,xd1,xd2)
    use shapes, only: cyl_inst_nf
    real(c_float), intent(out) :: col(cyl_inst_nf)
    real(c_float), intent(in) :: x1(3), x2(3), r, rgba(4), border, bcol(3), delta, outward(3)
    complex(c_float_complex), intent(in) :: xd1(3), xd2(3)

    col(1:3) = x1
    col(4:6) = x2
    col(7) = r
    col(8:11) = rgba
    col(12) = border
    col(13:15) = bcol
    col(16) = delta
    col(17:19) = outward
    col(20:22) = real(xd1,c_float)
    col(23:25) = aimag(xd1)
    col(26:28) = real(xd2,c_float)
    col(29:31) = aimag(xd2)

  end subroutine cyl_pack

  !> Pack one mesh instance (model matrix columns + color + per-vertex
  !> vibration deltas) into column col. The deltas d1/d2/d3 correspond to the
  !> reference-triangle corners (polyhedra faces); they are zero when absent
  !> (planes, cones).
  subroutine mesh_pack(col,model,rgba,d1,d2,d3)
    use shapes, only: mesh_inst_nf
    real(c_float), intent(out) :: col(mesh_inst_nf)
    real(c_float), intent(in) :: model(4,4), rgba(4)
    complex(c_float_complex), intent(in), optional :: d1(3), d2(3), d3(3)

    col(1:16) = reshape(model,(/16/)) ! column-major: col1..col4
    col(17:20) = rgba
    col(21:38) = 0._c_float
    if (present(d1)) then
       col(21:23) = real(d1,c_float)
       col(24:26) = aimag(d1)
    end if
    if (present(d2)) then
       col(27:29) = real(d2,c_float)
       col(30:32) = aimag(d2)
    end if
    if (present(d3)) then
       col(33:35) = real(d3,c_float)
       col(36:38) = aimag(d3)
    end if

  end subroutine mesh_pack

  !> Build the model matrix that maps the unit cone mesh onto the cone from
  !> base x1 to apex x2 with base radius rad (same convention as draw_cone).
  subroutine cone_model(x1,x2,rad,model)
    use tools_math, only: cross_cfloat
    real(c_float), intent(in) :: x1(3), x2(3), rad
    real(c_float), intent(out) :: model(4,4)

    real(c_float) :: xmid(3), xdif(3), up(3), crs(3), blen, ca, sa, axis(3), temp(3)

    model = eye4
    xmid = 0.5_c_float * (x1 + x2)
    xdif = x2 - x1
    blen = norm2(xdif)
    if (blen < 1e-4_c_float) return
    xdif = xdif / blen
    up = (/0._c_float,0._c_float,1._c_float/)
    crs = cross_cfloat(up,xdif)
    model(1:3,4) = xmid
    if (dot_product(crs,crs) > 1e-14_c_float) then
       ! xdif and up are unit vectors: cos is xdif(3), sin is |up x xdif|
       ca = xdif(3)
       sa = norm2(crs)
       axis = crs / sa
       temp = (1._c_float - ca) * axis
       model(1,1) = ca + temp(1) * axis(1)
       model(2,1) = temp(1) * axis(2) + sa * axis(3)
       model(3,1) = temp(1) * axis(3) - sa * axis(2)
       model(1,2) = temp(2) * axis(1) - sa * axis(3)
       model(2,2) = ca + temp(2) * axis(2)
       model(3,2) = temp(2) * axis(3) + sa * axis(1)
       model(1,3) = temp(3) * axis(1) + sa * axis(2)
       model(2,3) = temp(3) * axis(2) - sa * axis(1)
       model(3,3) = ca + temp(3) * axis(3)
    elseif (xdif(3) < 0._c_float) then
       ! the cone axis is antiparallel to up, so the cross product above
       ! degenerates and gives no rotation axis. Leaving the identity would
       ! point the cone the opposite way (a backwards arrowhead), so apply the
       ! half turn by hand: a rotation of pi about x takes +z to -z
       model(2,2) = -1._c_float
       model(3,3) = -1._c_float
    end if
    model(:,1) = model(:,1) * rad
    model(:,2) = model(:,2) * rad
    model(:,3) = model(:,3) * blen

  end subroutine cone_model

  !> Calculate the vertices for the given text and adds them to
  !> nvert/vert, on-scene version. x0 = world position of the label
  !> (equilibrium; the vibration displacement is applied in the shader from
  !> the xdelta packed with each vertex). r = radius of the associated atom.
  subroutine calc_text_onscene_vertices(text,x0,r,siz,nvert,vert,shift,centered,xdelta,angle,off2)
    use interfaces_cimgui
    use shapes, only: text_vert_nf
    use gui_main, only: g, fontbakesize_large, uiscale
    use types, only: realloc
    use param, only: newline, bohrtoa
    character(len=*), intent(in) :: text
    real(c_float), intent(in) :: x0(3)
    real(c_float), intent(in) :: r
    real(c_float), intent(in) :: siz
    integer(c_int), intent(inout) :: nvert
    real(c_float), allocatable, intent(inout) :: vert(:,:)
    real(c_float), intent(in), optional :: shift(3)
    logical, intent(in), optional :: centered
    complex(c_float_complex), intent(in), optional :: xdelta(3)
    real(c_float), intent(in), optional :: angle ! screen-space rotation of the glyphs (radians)
    real(c_float), intent(in), optional :: off2(2) ! screen-space (NDC) offset applied after rotation

    integer :: i, j, nline, nvert0, nlen, b0, cp, k
    real(c_float) :: ca, sa, vx, vy
    type(c_ptr) :: cptr
    type(ImFontGlyph), pointer :: glyph
    real(c_float) :: xpos, ypos, lheight, shift_(3)
    complex(c_float_complex) :: xdelta_(3)
    logical :: centered_
    real(c_float), allocatable :: xlen(:)
    integer, allocatable :: jlen(:)

    real(c_float), parameter :: rshift = 0.01_c_float

    ! initialize
    centered_ = .false.
    if (present(centered)) centered_ = centered
    shift_ = 0._c_float
    if (present(shift)) shift_ = shift / real(bohrtoa,c_float)
    xdelta_ = (0._c_float,0._c_float)
    if (present(xdelta)) xdelta_ = xdelta
    if (.not.allocated(vert)) then
       allocate(vert(text_vert_nf,100))
       nvert = 0
    end if
    nvert0 = nvert

    ! initial variables
    xpos = 0._c_float
    ypos = 0._c_float
    ! glyph metrics are baked at fontbakesize_large*uiscale, so the line height
    ! (used for line advance and vertical centering) must match that baked size
    lheight = fontbakesize_large * uiscale
    if (centered_) then
       nline = 1
       allocate(xlen(10),jlen(10))
       jlen(1) = nvert+1
       xlen(1) = 0._c_float
    end if

    ! loop over characters
    nlen = len_trim(text)
    i = 0
    do while (i < nlen)
       i = i + 1
       ! newline: start a new line and move on to the next character
       if (text(i:i) == newline) then
          xpos = 0._c_float
          ypos = ypos + lheight
          if (centered_) then
             nline = nline + 1
             if (nline+1 > size(xlen,1)) then
                call realloc(xlen,2*nline)
                call realloc(jlen,2*nline)
             end if
             xlen(nline) = 0._c_float
             jlen(nline) = nvert+1
          end if
          cycle
       end if

       ! decode one UTF-8 code point starting at byte i, advancing i past its
       ! continuation bytes. The baked font ranges are all within the BMP
       ! (<= U+27BF), so 1-3 byte sequences cover every drawable glyph; a 4-byte
       ! lead byte or a malformed/truncated sequence falls through to the raw
       ! byte. Decoding here (rather than looking up glyphs by raw byte) lets
       ! scene labels use normal UTF-8 literals, matching the ImGui widgets.
       b0 = ichar(text(i:i))
       if (b0 < 128) then
          cp = b0
       elseif (b0 >= 224 .and. b0 < 240 .and. i+2 <= nlen) then
          cp = ior(ior(ishft(iand(b0,15),12),ishft(iand(ichar(text(i+1:i+1)),63),6)),&
             iand(ichar(text(i+2:i+2)),63))
          i = i + 2
       elseif (b0 >= 192 .and. b0 < 224 .and. i+1 <= nlen) then
          cp = ior(ishft(iand(b0,31),6),iand(ichar(text(i+1:i+1)),63))
          i = i + 1
       else
          cp = b0
       end if

       ! get the glyph
       cptr = ImFont_FindGlyph(g%Font,int(cp,c_int16_t))
       call c_f_pointer(cptr,glyph)

       ! add to the vertices
       if (nvert+6 > size(vert,2)) call realloc(vert,int(text_vert_nf),2*(nvert+6))
       do j = nvert+1, nvert+6
          vert(1:3,j) = x0
          vert(4:5,j) = shift_(1:2)
          vert(6,j) = r + rshift + shift_(3)
          vert(11:13,j) = real(xdelta_,c_float)
          vert(14:16,j) = aimag(xdelta_)
       end do

       vert(7:8,nvert+1) = (/xpos + glyph%X0, ypos + glyph%Y1/)
       vert(7:8,nvert+2) = (/xpos + glyph%X0, ypos + glyph%Y0/)
       vert(7:8,nvert+3) = (/xpos + glyph%X1, ypos + glyph%Y0/)
       vert(7:8,nvert+4) = (/xpos + glyph%X0, ypos + glyph%Y1/)
       vert(7:8,nvert+5) = (/xpos + glyph%X1, ypos + glyph%Y0/)
       vert(7:8,nvert+6) = (/xpos + glyph%X1, ypos + glyph%Y1/)

       vert(9:10,nvert+1) = (/glyph%U0, glyph%V1/)
       vert(9:10,nvert+2) = (/glyph%U0, glyph%V0/)
       vert(9:10,nvert+3) = (/glyph%U1, glyph%V0/)
       vert(9:10,nvert+4) = (/glyph%U0, glyph%V1/)
       vert(9:10,nvert+5) = (/glyph%U1, glyph%V0/)
       vert(9:10,nvert+6) = (/glyph%U1, glyph%V1/)
       nvert = nvert + 6

       ! advance xpos
       xpos = xpos + glyph%AdvanceX

       ! update
       if (centered_) then
          xlen(nline) = max(xlen(nline),xpos)
       end if
    end do
    if (centered_) then
       jlen(nline+1) = nvert+1

       do i = 1, nline
          vert(7,jlen(i):jlen(i+1)-1) = vert(7,jlen(i):jlen(i+1)-1) - 0.5_c_float * xlen(i)
       end do
       vert(8,jlen(1):nvert) = vert(8,jlen(1):nvert) - 0.5_c_float * nline * lheight
    end if
    ! scale to on-screen size. The render texture is presented right-side up
    ! (see draw_view) but ImGui glyph quads use a y-down layout, so the vertical
    ! offset is negated (folded into the scaling) to keep on-scene text upright.
    ! This reverses the quad winding, so culling must be disabled where these
    ! vertices are drawn.
    vert(7,nvert0+1:nvert) =  vert(7,nvert0+1:nvert) * siz
    vert(8,nvert0+1:nvert) = -vert(8,nvert0+1:nvert) * siz

    ! optional screen-space rotation of the (now NDC) glyph offsets,
    ! plus an NDC shift; used for oriented labels
    if (present(angle)) then
       if (angle /= 0._c_float) then ! degenerate/horizontal labels use angle 0 (no rotation)
          ca = cos(angle)
          sa = sin(angle)
          do k = nvert0+1, nvert
             vx = vert(7,k)
             vy = vert(8,k)
             vert(7,k) = ca*vx - sa*vy
             vert(8,k) = sa*vx + ca*vy
          end do
       end if
    end if
    if (present(off2)) then
       vert(7,nvert0+1:nvert) = vert(7,nvert0+1:nvert) + off2(1)
       vert(8,nvert0+1:nvert) = vert(8,nvert0+1:nvert) + off2(2)
    end if

  end subroutine calc_text_onscene_vertices

  !> Build the ordered atom list for a measurement from the current
  !> selection plus the clicked atom idx: aidx(:,1..nmsel) = selected
  !> anchors, aidx(:,nmsel+1) = clicked atom, n = nmsel+1. Returns
  !> .false. (no measurement possible) if no atom is under the cursor,
  !> the selection is not 1..3 atoms, or the clicked atom repeats a
  !> selected anchor.
  function measure_build_idx(s,idx,aidx,n) result(ok)
    type(scene), intent(in) :: s
    integer, intent(in) :: idx(5)
    integer, intent(out) :: aidx(4,4)
    integer, intent(out) :: n
    logical :: ok

    integer :: k

    ok = .false.
    if (idx(1) == 0) return
    if (s%nmsel < 1 .or. s%nmsel > 3) return
    ! the clicked atom must not repeat one of the selected anchors
    do k = 1, s%nmsel
       if (idx(5) == s%msel(5,k)) return
    end do
    ! selected anchors, then the clicked atom
    n = s%nmsel + 1
    do k = 1, s%nmsel
       aidx(:,k) = s%msel(1:4,k)
    end do
    aidx(:,n) = idx(1:4)
    ok = .true.

  end function measure_build_idx

  !> Toggle the measurement made of the ordered atom list aidx(:,1:n) in the
  !> scene's measurement representation: remove it if that exact measurement is
  !> already there, otherwise append it (creating the representation if there is
  !> none). This is what makes a second click on the same atoms undo the first.
  subroutine measure_toggle(s,aidx,n)
    use representations, only: measure_append, measure_delete, measure_find
    type(scene), intent(inout), target :: s
    integer, intent(in) :: aidx(4,4)
    integer, intent(in) :: n

    integer :: irep, ni, k
    real*8 :: xf(3,4)

    ! find (or create) the measurement representation
    irep = measure_rep_id(s,.true.)
    if (irep == 0) return

    ni = measure_find(s%rep(irep)%measure,aidx,n)
    if (ni == 0) then
       ! a new measurement (selected in the editor)
       call measure_append(s%rep(irep)%measure,s%id,aidx,n)
    elseif (s%rep(irep)%measure%item(ni)%anchors_xfrac(s%id,xf)) then
       ! this exact measurement is already there: remove it
       call measure_delete(s%rep(irep)%measure,ni)
    else
       ! it is stale (its atoms or CPs changed): picking the same anchors
       ! again revives it with the current stamps
       do k = 1, n
          call s%rep(irep)%measure%item(ni)%set_anchor(k,s%id,aidx(:,k))
       end do
       s%rep(irep)%measure%isel = ni
    end if
    s%forcebuildlists = .true.

  end subroutine measure_toggle

  !> Return the id of the scene's measurement representation. If
  !> create is true and none exists, add one and return its
  !> id. Returns 0 if not found (and not created).
  function measure_rep_id(s,create) result(irep)
    use representations, only: reptype_measure, repflavor_measure
    type(scene), intent(inout), target :: s
    logical, intent(in) :: create
    integer :: irep

    integer :: i

    irep = 0
    do i = 1, s%nrep
       if (.not.s%rep(i)%isinit) cycle
       if (s%rep(i)%type == reptype_measure) then
          irep = i
          return
       end if
    end do
    if (create) call s%add_representation(reptype_measure,repflavor_measure,id=irep)

  end function measure_rep_id

  !> Whether measurement item involves the atom aidx (cell atom id + lattice
  !> vector) as any of its anchors.
  function measure_has_atom(item,aidx) result(has)
    use representations, only: measurement_item
    type(measurement_item), intent(in) :: item
    integer, intent(in) :: aidx(4)
    logical :: has

    integer :: k

    has = .false.
    do k = 1, item%n
       if (all(int(item%idx(:,k)) == aidx)) then
          has = .true.
          return
       end if
    end do

  end function measure_has_atom

  !> Point the reference rr to the object in slot id of scene s (none
  !> if there is no object there).
  module subroutine rep_ref_set(rr,s,id)
    class(rep_ref), intent(inout) :: rr
    type(scene), intent(in) :: s
    integer, intent(in) :: id

    rr%id = 0
    rr%uid = 0
    if (id < 1 .or. id > s%nrep) return
    if (.not.s%rep(id)%isinit) return
    rr%id = id
    rr%uid = s%rep(id)%uid

  end subroutine rep_ref_set

  !> The slot in scene s of the object the reference rr was set to, or
  !> 0 if it is gone. Usually the slot the reference was set to; else
  !> (an undo brought the object back to another slot) the object is
  !> searched for.
  module function rep_ref_get(rr,s) result(id)
    use representations, only: rep_slot_of
    class(rep_ref), intent(in) :: rr
    type(scene), intent(in) :: s
    integer :: id

    id = 0
    if (rr%uid <= 0 .or. .not.allocated(s%rep)) return
    if (rr%id >= 1 .and. rr%id <= s%nrep) then
       if (s%rep(rr%id)%isinit .and. s%rep(rr%id)%uid == rr%uid) then
          id = rr%id
          return
       end if
    end if
    id = rep_slot_of(s%rep,s%nrep,rr%uid)

  end function rep_ref_get

  !> True if the object the reference rr was set to is still in
  !> scene s.
  module function rep_ref_ok(rr,s) result(ok)
    class(rep_ref), intent(in) :: rr
    type(scene), intent(in) :: s
    logical :: ok

    ok = (rr%get(s) > 0)

  end function rep_ref_ok

  !> True if the references rr and other point to the same object.
  !> Compared by identifier: the slot of one of them may be out of date
  !> (an undo moved the object). Two references to the same empty slot
  !> are the same too, as in field_ref.
  module function rep_ref_same(rr,other) result(same)
    class(rep_ref), intent(in) :: rr
    type(rep_ref), intent(in) :: other
    logical :: same

    same = (rr%uid == other%uid .and. (rr%uid > 0 .or. rr%id == other%id))

  end function rep_ref_same

  !> The parallel runs a bond cylinder of the given order and radius r
  !> is drawn as: nseg runs at lateral offsets dl(1:nseg), each dashed
  !> if dsh. Aromatic (-1): solid ring exterior (+) and dashed interior
  !> (-); dashed (0); double (2); triple (3); single (1) or flat (< -1).
  module subroutine cyl_bond_runs(order,r,nseg,dl,dsh)
    integer(c_int), intent(in) :: order
    real(c_float), intent(in) :: r
    integer, intent(out) :: nseg
    real(c_float), intent(out) :: dl(3)
    logical, intent(out) :: dsh(3)

    dl = 0._c_float
    dsh = .false.
    select case (order)
    case (-1)
       nseg = 2
       dl(1) = 0.75_c_float*r
       dl(2) = -0.75_c_float*r
       dsh(2) = .true.
    case (0)
       nseg = 1
       dsh(1) = .true.
    case (2)
       nseg = 2
       dl(1) = 0.75_c_float*r
       dl(2) = -0.75_c_float*r
    case (3)
       nseg = 3
       dl(1) = 1.35_c_float*r
       dl(3) = -1.35_c_float*r
    case default
       nseg = 1
    end select

  end subroutine cyl_bond_runs

  !> Number of dashes of a dashed run of bond cylinder c, from its
  !> length and dash period.
  module function cyl_dash_count(c) result(ndash)
    use shapes, only: dl_cylinder
    type(dl_cylinder), intent(in) :: c
    integer :: ndash

    ndash = min(64, max(1, nint(norm2(c%x2 - c%x1) / max(c%dashlen,1e-4_c_float))))

  end function cyl_dash_count

end submodule proc
