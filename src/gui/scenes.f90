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

! Scene object and GL rendering utilities
module scenes
  use iso_c_binding
  use shapes, only: scene_objects, scene_glbuffers, glb_cone, glb_plane, glb_tri,&
     glb_conescr, dl_cylinder_over, dl_mesh
  use representations, only: representation, rep_shape, shapekind_arrow, arrow_radius_def,&
     arrow_length_def, shape_rgb_def, reptype_NUM
  use display, only: scene_display
  use types, only: neighstar
  implicit none

  private

  !> Smallest half-window at the reset zoom (bohr)
  real(c_float), parameter :: hside_min = 10._c_float

  !> Zoom minimum and maximum
  real(c_float), parameter, public :: min_zoom = 1._c_float
  real(c_float), parameter, public :: max_zoom = 100._c_float

  !> The space a scene shows: real space (the structure) or reciprocal
  !> space (the reciprocal lattice, its Brillouin zone, k-space data).
  !> The two have different units, so a scene holds the objects of one
  !> space only.
  integer, parameter, public :: space_real = 0
  integer, parameter, public :: space_recip = 1

  !> Animation default parameters
  real*8, parameter, public :: anim_speed_default = 4d0
  real*8, parameter, public :: anim_amplitude_default = 5d0
  real*8, parameter, public :: anim_amplitude_max = 15d0
  real*8, parameter, public :: anim_speed_max = 50d0

  !> The objects of a scene in the undo history of the system
  !> (systems): copies of the objects, with the slots they were in, the
  !> Display, and the background color of the scene. The neighbor
  !> stars of the bonds, the symmetry elements, and the caches of the
  !> isosurfaces (samples, meshes, histogram) are never copied. Saved
  !> iff rep is allocated. The objects are known by their uid.
  type scene_objstate
     integer :: gen = 0 ! generation of the scene it was saved from (scene%gen)
     integer :: nbuild = -1 ! builds of the scene when it was saved (scene%nbuild)
     ! the settings of the scene (not those of the camera, which camera
     ! lock shares between scenes: projection, reset distance)
     real(c_float) :: bgcolor(3) = 0._c_float ! background color
     integer, allocatable :: islot(:) ! slot of each object in the scene (rep(:))
     type(representation), allocatable :: rep(:) ! the objects
     type(scene_display) :: disp ! the Display
  end type scene_objstate
  public :: scene_objstate

  !> The camera of a scene, as it is saved: what update_view_matrix
  !> and update_projection_matrix make the view and projection
  !> matrices from (the window ratio is the window's own).
  type scene_camera
     real(c_float) :: camresetdist = 0._c_float ! camera reset distance
     logical :: isortho = .true. ! projection: .true. = orthographic, .false. = perspective
     real(c_float) :: ortho_fov = 0._c_float ! orthographic field of view
     real(c_float) :: persp_fov = 0._c_float ! perspective field of view
     real(c_float) :: campos(3) = 0._c_float ! position of the camera (tworld coords)
     real(c_float) :: camfront(3) = 0._c_float ! camera front vec (tworld coords)
     real(c_float) :: camup(3) = 0._c_float ! camera up vec (tworld coords)
     real(c_float) :: world(4,4) = 0._c_float ! world transform matrix
   contains
     procedure :: write_json => scene_camera_write_json ! write to a JSON object
     procedure :: read_json => scene_camera_read_json ! read from a JSON object
  end type scene_camera
  public :: scene_camera

  !> A triangle mesh that a window shows in the scene for as long as
  !> it asks for it in every frame (show_transient_mesh).
  type scene_transmesh
     integer*8 :: owner = 0 ! uid of the window that shows it
     integer :: itag = 0 ! which of the meshes of that window it is
     logical :: armed = .false. ! asked for in this frame
     type(dl_mesh) :: mesh ! the mesh, in the frame of the scene
  end type scene_transmesh

  !> Scene: objects from the system to be drawn and plot settings
  type scene
     integer :: isinit = 0 ! 0=uninitialized, 1=initialized but not built, 2=init and built
     integer :: gen = 0 ! generation, one more at each init (the objects of earlier ones are gone)
     integer :: id ! system ID
     integer :: space = space_real ! the space of the objects (space_real/space_recip); kept by init and end
     integer, allocatable :: iord(:) ! the representation order
     logical :: forcesort = .false. ! force sort the representations
     logical :: forceresetcam = .false. ! force reset of the camera
     logical :: forcebuildlists ! force rebuild of lists
     logical :: nextbuildlists_fixcam = .false. ! if true, next build_lists skips camera translation
     real*8 :: nextbuildlists_shift(3) = 0d0 ! with fixcam, the content moved by minus this: the next build_lists leaves it where it was
     real*8 :: buildmolx0(3) = 0d0 ! molecular cell origin at the last build_lists (molecules)
     logical :: buildismol = .false. ! the system was a molecule at the last build_lists
     integer :: buildncel = -1 ! number of cell atoms at the last build_lists (-1 = never built)
     real*8 :: timelastrender = 0d0 ! time when the view was last rendered
     real*8 :: timelastbuild = 0d0 ! time of the last build
     integer :: nbuild = 0 ! number of builds (of the draw lists)
     integer :: fieldgen_built = -1 ! system field-set generation at the last build (sys%fieldgen)
     real*8 :: timelastcamchange = 0d0 ! time the camera was last changed
     real*8 :: timerefanimation = 0d0 ! reference time for the animation
     real(c_float) :: scenerad = 1d0 ! scene radius
     real(c_float) :: scenecenter(3) ! scene center (world coords)
     real(c_float) :: scenexmin(3) ! scene xmin (world coords)
     real(c_float) :: scenexmax(3) ! scene xmax (world coords)
     real(c_float) :: resetrot(4,4) ! world rotation at camera reset
     real(c_float) :: resetext(3) ! scene extents along  reset-frame axes (bohr)
     type(scene_display) :: disp ! the Display: which part of the system every object draws
     ! scene appearance settings
     real(c_float) :: bgcolor(3) ! background color
     ! scene transformation matrices and camera options
     logical :: iscaminit = .false. ! true if the camera has been initialized
     real(c_float) :: camresetdist ! camera reset distance
     real(c_float) :: camratio ! window ratio for the camera
     logical :: isortho = .true. ! projection: .true. = orthographic, .false. = perspective
     real(c_float) :: ortho_fov ! orthographic field of view
     real(c_float) :: persp_fov ! perspective field of view
     real(c_float) :: campos(3) ! position of the camera (tworld coords)
     real(c_float) :: camfront(3) ! camera front vec (tworld coords)
     real(c_float) :: camup(3) ! camera up vec (tworld coords)
     real(c_float) :: world(4,4) ! world transform matrix
     real(c_float) :: view(4,4) ! view transform matrix
     real(c_float) :: projection(4,4) ! projection transform matrix
     real(c_float) :: viewuv0(2) = 0._c_float ! texture UV of the lower corner of the visible (cropped) region
     logical :: hasanchoredobj = .false. ! true if any object is anchored to the window borders (needs re-render on resize)
     integer*8 :: lockedcam = 0 ! 0=no, -1=global locking group, else the locking group (uid of the group master system)
     type(scene_camera), allocatable :: campending ! camera to take once the first camera reset is done (a loaded scene file)
     real(c_float), allocatable :: rotpending(:,:) ! orientation (3x3) to take about the scene center at the next render (switch of space)
     ! list of representations
     integer :: nrep = 0 ! number of representation
     type(representation), allocatable :: rep(:) ! representations
     integer, allocatable :: icount(:) ! last rep counter, for unique names
     logical :: autoadded(reptype_NUM) = .false. ! whether an object of this kind was added (automatic ones: once per scene)
     ! transient representations: rearmed every frame
     integer :: nreptrans = 0 ! number of transient representation slots (may contain holes)
     type(representation), allocatable :: reptrans(:) ! transient representations (slot in use iff reptrans(i)%isinit)
     ! transient meshes: rearmed every frame
     integer :: nmshtrans = 0 ! number of transient meshes
     type(scene_transmesh), allocatable :: mshtrans(:) ! transient meshes (1:nmshtrans, no holes)
     ! the whole cell in the vacuum directions (show_full_cell), rearmed every frame
     logical :: fullcell = .false. ! the unit cell objects draw the whole cell
     logical :: fullcell_armed = .false. ! asked for in this frame
     ! measure atom sets
     integer :: nmsel
     integer :: msel(5,4) ! 1 is atom cell ID, 2:4 is lattice vector, 5 is sphere ID
     real*8 :: timelastselect = -1d0 ! geometry-change time when the measure selection was last set (for staleness)
     ! draw lists packed in a scene object
     type(scene_objects) :: obj
     ! per-scene OpenGL instance buffers (created lazily on first render)
     type(scene_glbuffers) :: gl
     ! vibration animation
     integer :: animation = 0 ! animate the scene? 0=off, 1=manual, 2=automatic
     integer :: iqpt_selected = 0 ! selected q-point in the vibrations window
     integer :: ifreq_selected = 0 ! selected frequency in the vibrations window
     real*8 :: anim_speed = anim_speed_default ! animation speed
     real*8 :: anim_amplitude = anim_amplitude_default ! animation amplitude
     real*8 :: anim_phase = 0d0 ! animation phase (manual)
     ! vibration displacement arrows
     logical :: vibarrow_show = .true. ! draw the displacement arrows for the selected mode
     real*8 :: vibarrow_length = arrow_length_def ! arrow length of the largest-amplitude atom (bohr)
     type(rep_shape) :: vibarrow = rep_shape(kind=shapekind_arrow,rad=arrow_radius_def,&
        rgb=shape_rgb_def) ! style of the arrows
     ! the transient shapes object holding the arrows ((owner,tag), 0 = none);
     ! its list is regenerated by the scene build
     integer*8 :: vibarrow_owner = 0
     integer :: vibarrow_tag = 0
     ! what the arrow list was generated from
     integer :: vibarrow_geniqpt = 0
     integer :: vibarrow_genifreq = 0
     real*8 :: vibarrow_genphase = 0d0
     real*8 :: vibarrow_genlength = -1d0
     type(rep_shape) :: vibarrow_gen
   contains
     procedure :: init => scene_init
     procedure :: end => scene_end
     procedure :: reset => scene_reset
     procedure :: reset_animation => scene_reset_animation
     procedure :: vib_amplitude => scene_vib_amplitude
     procedure :: clear_vib_mode => scene_clear_vib_mode
     procedure :: reset_atom_colors => scene_reset_atom_colors
     procedure :: build_lists => scene_build_lists
     procedure :: render => scene_render
     procedure :: renderpick => scene_render_pick
     procedure :: set_style_defaults => scene_set_style_defaults
     procedure :: cam_copy => scene_cam_copy
     procedure :: cam_get => scene_cam_get
     procedure :: cam_put => scene_cam_put
     procedure :: cam_zoom => scene_cam_zoom
     procedure :: cam_move => scene_cam_move
     procedure :: cam_rotate => scene_cam_rotate
     procedure :: representation_menu
     procedure :: get_new_representation_id
     procedure :: update_projection_matrix
     procedure :: update_view_matrix
     procedure :: align_view_axis
     procedure :: select_atom
     procedure :: toggle_measurement => scene_toggle_measurement
     procedure :: toggle_measurement_sel => scene_toggle_measurement_sel
     procedure :: add_representation
     procedure :: objects_save => scene_objects_save
     procedure :: undo_note => scene_undo_note
     procedure :: objects_restore => scene_objects_restore
     procedure :: add_cps_maybe => scene_add_cps_maybe
     procedure :: show_cps => scene_show_cps
     procedure :: set_kind_shown => scene_set_kind_shown
     procedure :: set_atprop_colors => scene_set_atprop_colors ! color the atoms by an atomic property, or by element
     procedure :: set_style => scene_set_style
     procedure :: reap_transient_representations => scene_reap_transient_representations
     procedure :: show_full_cell => scene_show_full_cell
     procedure :: show_transient_shapes => scene_show_transient_shapes
     procedure :: show_transient_mesh => scene_show_transient_mesh
     procedure :: show_transient_vibarrows => scene_show_transient_vibarrows
     procedure :: show_transient_text => scene_show_transient_text
     procedure :: show_transient_symelems => scene_show_transient_symelems
     procedure :: show_transient_iso => scene_show_transient_iso
     procedure :: show_transient_polyhedra => scene_show_transient_polyhedra
     procedure :: show_transient_spacefill => scene_show_transient_spacefill
     procedure :: show_transient_latvec => scene_show_transient_latvec
     procedure :: show_transient_guest => scene_show_transient_guest
     procedure :: guests_stale => scene_guests_stale
     procedure :: keep_transient_guest => scene_keep_transient_guest ! a transient guest becomes an object of the scene
     procedure :: overlay_zoom_factor => scene_overlay_zoom_factor
     procedure :: text_box => scene_text_box
     procedure :: overlay_map => scene_overlay_map
     procedure :: export_obj => scene_export_obj
  end type scene
  public :: scene

  !> A reference to an object of a scene: its slot, and the unique
  !> identifier of the object that was in the slot when the reference
  !> was set. The reference resolves to the slot only while that same
  !> object is there, not after it is removed or another object takes
  !> the slot. Same methods as the reference to a field (field_ref,
  !> systemmod); "none" is slot 0 here (the objects start at 1).
  type rep_ref
     integer :: id = 0 ! slot of the object (s%rep; 0 = none)
     integer*8 :: uid = 0 ! unique identifier of that object (0 = none)
   contains
     procedure :: set => rep_ref_set ! point to the object in a slot
     procedure :: get => rep_ref_get ! the slot of the object, 0 if it is gone
     procedure :: ok => rep_ref_ok ! the object pointed to is still there
     procedure :: same => rep_ref_same ! both point to the same object
  end type rep_ref
  public :: rep_ref

  ! module procedure interfaces
  interface
     ! scene
     module subroutine scene_init(s,isys,space)
       class(scene), intent(inout), target :: s
       integer, intent(in) :: isys
       integer, intent(in), optional :: space
     end subroutine scene_init
     module subroutine scene_end(s)
       class(scene), intent(inout), target :: s
     end subroutine scene_end
     module subroutine scene_reset(s)
       class(scene), intent(inout), target :: s
     end subroutine scene_reset
     module subroutine scene_reset_animation(s)
       class(scene), intent(inout), target :: s
     end subroutine scene_reset_animation
     module function scene_vib_amplitude(s) result(fac)
       class(scene), intent(in) :: s
       real*8 :: fac
     end function scene_vib_amplitude
     module subroutine scene_clear_vib_mode(s)
       class(scene), intent(inout) :: s
     end subroutine scene_clear_vib_mode
     module subroutine scene_reset_atom_colors(s)
       class(scene), intent(inout), target :: s
     end subroutine scene_reset_atom_colors
     module subroutine scene_build_lists(s,nopreviews)
       class(scene), intent(inout), target :: s
       logical, intent(in), optional :: nopreviews
     end subroutine scene_build_lists
     module subroutine scene_render(s,nopreviews)
       class(scene), intent(inout), target :: s
       logical, intent(in), optional :: nopreviews
     end subroutine scene_render
     module subroutine scene_render_pick(s,bondpick,atoms,latonly)
       class(scene), intent(inout), target :: s
       logical, intent(in) :: bondpick
       logical, intent(in), optional :: atoms
       logical, intent(in), optional :: latonly
     end subroutine scene_render_pick
     module function scene_overlay_zoom_factor(s) result(f)
       class(scene), intent(in) :: s
       real(c_float) :: f
     end function scene_overlay_zoom_factor
     module subroutine scene_overlay_map(s,winpos,scalewithzoom,o,m)
       class(scene), intent(inout), target :: s
       real*8, intent(in) :: winpos(2)
       logical, intent(in) :: scalewithzoom
       real*8, intent(out) :: o(2), m(2,3)
     end subroutine scene_overlay_map
     module subroutine scene_text_box(s,uid,item,ok,bmin,bmax,anc)
       class(scene), intent(inout), target :: s
       integer*8, intent(in) :: uid
       integer, intent(in) :: item
       logical, intent(out) :: ok
       real(c_float), intent(out) :: bmin(2), bmax(2), anc(2)
     end subroutine scene_text_box
     module subroutine scene_set_style_defaults(s)
       class(scene), intent(inout), target :: s
     end subroutine scene_set_style_defaults
     module subroutine scene_cam_copy(s,si)
       class(scene), intent(inout), target :: s
       type(scene), intent(in), target :: si
     end subroutine scene_cam_copy
     module subroutine scene_camera_write_json(cam,json,p)
       use json_module, only: json_value, json_core
       class(scene_camera), intent(in) :: cam
       type(json_core), intent(inout) :: json
       type(json_value), pointer, intent(inout) :: p
     end subroutine scene_camera_write_json
     module function scene_camera_read_json(cam,json,p) result(ok)
       use json_module, only: json_value, json_core
       class(scene_camera), intent(inout) :: cam
       type(json_core), intent(inout) :: json
       type(json_value), pointer, intent(in) :: p
       logical :: ok
     end function scene_camera_read_json
     module subroutine scene_cam_get(s,cam)
       class(scene), intent(in) :: s
       type(scene_camera), intent(out) :: cam
     end subroutine scene_cam_get
     module subroutine scene_cam_put(s,cam)
       class(scene), intent(inout), target :: s
       type(scene_camera), intent(in) :: cam
     end subroutine scene_cam_put
     module subroutine scene_cam_zoom(s,ratio)
       class(scene), intent(inout), target :: s
       real(c_float), intent(in) :: ratio
     end subroutine scene_cam_zoom
     module subroutine scene_cam_move(s,xc)
       class(scene), intent(inout), target :: s
       real(c_float), intent(in) :: xc(3)
     end subroutine scene_cam_move
     module subroutine scene_cam_rotate(s,axis,ang)
       class(scene), intent(inout), target :: s
       real(c_float), intent(in) :: axis(3)
       real(c_float), intent(in) :: ang
     end subroutine scene_cam_rotate
     module function representation_menu(s,idparent) result(changed)
       class(scene), intent(inout), target :: s
       integer(c_int), intent(in) :: idparent
       logical :: changed
     end function representation_menu
     module function get_new_representation_id(s) result(id)
       class(scene), intent(inout), target :: s
       integer :: id
     end function get_new_representation_id
     module subroutine update_projection_matrix(s)
       class(scene), intent(inout), target :: s
     end subroutine update_projection_matrix
     module subroutine update_view_matrix(s)
       class(scene), intent(inout), target :: s
     end subroutine update_view_matrix
     module subroutine align_view_axis(s,iaxis,iup)
       class(scene), intent(inout), target :: s
       integer, intent(in) :: iaxis
       integer, intent(in), optional :: iup
     end subroutine align_view_axis
     module subroutine select_atom(s,idx)
       class(scene), intent(inout), target :: s
       integer, intent(in) :: idx(5)
     end subroutine select_atom
     module subroutine scene_toggle_measurement(s,idx)
       class(scene), intent(inout), target :: s
       integer, intent(in) :: idx(5)
     end subroutine scene_toggle_measurement
     module subroutine scene_toggle_measurement_sel(s)
       class(scene), intent(inout), target :: s
     end subroutine scene_toggle_measurement_sel
     module subroutine add_representation(s,itype,flavor,id)
       class(scene), intent(inout), target :: s
       integer, intent(in) :: itype
       integer, intent(in) :: flavor
       integer, intent(out), optional :: id
     end subroutine add_representation
     module subroutine scene_undo_note(s,label,gesture)
       class(scene), intent(inout), target :: s
       character(len=*), intent(in) :: label
       logical, intent(in), optional :: gesture
     end subroutine scene_undo_note
     module subroutine scene_objects_save(s,st)
       class(scene), intent(inout) :: s
       type(scene_objstate), intent(inout) :: st
     end subroutine scene_objects_save
     module subroutine scene_objects_restore(s,st,stfrom,done)
       class(scene), intent(inout), target :: s
       type(scene_objstate), intent(in) :: st
       type(scene_objstate), intent(in), optional :: stfrom
       logical, intent(out), optional :: done
     end subroutine scene_objects_restore
     module subroutine scene_add_cps_maybe(s)
       class(scene), intent(inout), target :: s
     end subroutine scene_add_cps_maybe
     module subroutine scene_show_cps(s,ifield)
       class(scene), intent(inout), target :: s
       integer, intent(in) :: ifield
     end subroutine scene_show_cps
     module subroutine scene_set_kind_shown(s,itype,flavor,shown,labeltype,labelprop)
       class(scene), intent(inout), target :: s
       integer, intent(in) :: itype
       integer, intent(in) :: flavor
       logical, intent(in) :: shown
       integer, intent(in), optional :: labeltype
       character(len=*), intent(in), optional :: labelprop
     end subroutine scene_set_kind_shown
     module subroutine scene_set_atprop_colors(s,on,apname,changed,icmap,icmap_auto,maprange,maprange_auto)
       class(scene), intent(inout), target :: s
       logical, intent(in) :: on
       character(len=*), intent(in) :: apname
       logical, intent(out) :: changed
       integer, intent(in), optional :: icmap
       logical, intent(in), optional :: icmap_auto
       real*8, intent(in), optional :: maprange(2)
       logical, intent(in), optional :: maprange_auto
     end subroutine scene_set_atprop_colors
     module subroutine scene_set_style(s,istyle)
       class(scene), intent(inout), target :: s
       integer, intent(in) :: istyle
     end subroutine scene_set_style
     module subroutine scene_reap_transient_representations(s)
       class(scene), intent(inout), target :: s
     end subroutine scene_reap_transient_representations
     module subroutine scene_show_full_cell(s)
       class(scene), intent(inout) :: s
     end subroutine scene_show_full_cell
     module subroutine scene_show_transient_shapes(s,owner,tag,shp,found,preview)
       class(scene), intent(inout), target :: s
       integer*8, intent(in) :: owner
       integer, intent(in) :: tag
       type(rep_shape), intent(in), optional :: shp(:)
       logical, intent(out), optional :: found
       logical, intent(in), optional :: preview
     end subroutine scene_show_transient_shapes
     module subroutine scene_show_transient_mesh(s,owner,tag,mesh,found)
       class(scene), intent(inout), target :: s
       integer*8, intent(in) :: owner
       integer, intent(in) :: tag
       type(dl_mesh), intent(in), optional :: mesh
       logical, intent(out), optional :: found
     end subroutine scene_show_transient_mesh
     module subroutine scene_show_transient_vibarrows(s,owner,tag)
       class(scene), intent(inout), target :: s
       integer*8, intent(in) :: owner
       integer, intent(in) :: tag
     end subroutine scene_show_transient_vibarrows
     module subroutine scene_show_transient_text(s,owner,tag,str,rgb,winpos,scale)
       class(scene), intent(inout), target :: s
       integer*8, intent(in) :: owner
       integer, intent(in) :: tag
       character(len=*), intent(in) :: str
       real(c_float), intent(in) :: rgb(3)
       real*8, intent(in) :: winpos(2)
       real*8, intent(in) :: scale
     end subroutine scene_show_transient_text
     module subroutine scene_show_transient_symelems(s,owner,tag,nop,iop)
       class(scene), intent(inout), target :: s
       integer*8, intent(in) :: owner
       integer, intent(in) :: tag
       integer, intent(in) :: nop
       integer, intent(in) :: iop(nop)
     end subroutine scene_show_transient_symelems
     module subroutine scene_show_transient_iso(s,owner,tag,id,found)
       class(scene), intent(inout), target :: s
       integer*8, intent(in) :: owner
       integer, intent(in) :: tag
       integer, intent(out) :: id
       logical, intent(out) :: found
     end subroutine scene_show_transient_iso
     module subroutine scene_show_transient_polyhedra(s,owner,tag,isc,isv,rmin,rmax,ihighlight)
       class(scene), intent(inout), target :: s
       integer*8, intent(in) :: owner
       integer, intent(in) :: tag
       logical, intent(in) :: isc(:)
       logical, intent(in) :: isv(:)
       real*8, intent(in) :: rmin
       real*8, intent(in) :: rmax
       integer, intent(in), optional :: ihighlight
     end subroutine scene_show_transient_polyhedra
     module subroutine scene_show_transient_spacefill(s,owner,tag,rad)
       class(scene), intent(inout), target :: s
       integer*8, intent(in) :: owner
       integer, intent(in) :: tag
       real*8, intent(in) :: rad(:)
     end subroutine scene_show_transient_spacefill
     module subroutine scene_show_transient_latvec(s,owner,tag,lattice,margin)
       class(scene), intent(inout), target :: s
       integer*8, intent(in) :: owner
       integer, intent(in) :: tag
       integer, intent(in) :: lattice
       integer, intent(in) :: margin
     end subroutine scene_show_transient_latvec
     module subroutine scene_show_transient_guest(s,owner,tag,isys,rot,trans,rgb,mix,alpha,radscale,&
        bondscale,hideh,pairs,pairtol)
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
     end subroutine scene_show_transient_guest
     module subroutine scene_keep_transient_guest(s,owner,tag,name,placed,id)
       class(scene), intent(inout), target :: s
       integer*8, intent(in) :: owner
       integer, intent(in) :: tag
       character(len=*), intent(in) :: name, placed
       integer, intent(out) :: id
     end subroutine scene_keep_transient_guest
     module function scene_guests_stale(s) result(stale)
       class(scene), intent(in) :: s
       logical :: stale
     end function scene_guests_stale
     ! rep_ref
     module subroutine rep_ref_set(rr,s,id)
       class(rep_ref), intent(inout) :: rr
       type(scene), intent(in) :: s
       integer, intent(in) :: id
     end subroutine rep_ref_set
     module function rep_ref_get(rr,s) result(id)
       class(rep_ref), intent(in) :: rr
       type(scene), intent(in) :: s
       integer :: id
     end function rep_ref_get
     module function rep_ref_ok(rr,s) result(ok)
       class(rep_ref), intent(in) :: rr
       type(scene), intent(in) :: s
       logical :: ok
     end function rep_ref_ok
     module function rep_ref_same(rr,other) result(same)
       class(rep_ref), intent(in) :: rr
       type(rep_ref), intent(in) :: other
       logical :: same
     end function rep_ref_same
     module subroutine cyl_bond_runs(order,r,nseg,dl,dsh)
       integer(c_int), intent(in) :: order
       real(c_float), intent(in) :: r
       integer, intent(out) :: nseg
       real(c_float), intent(out) :: dl(3)
       logical, intent(out) :: dsh(3)
     end subroutine cyl_bond_runs
     module function cyl_dash_count(c) result(ndash)
       use shapes, only: dl_cylinder
       type(dl_cylinder), intent(in) :: c
       integer :: ndash
     end function cyl_dash_count
     !xx! obj submodule !xx!
     module subroutine scene_export_obj(s,file,errmsg)
       class(scene), intent(inout), target :: s
       character*(*), intent(in) :: file
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine scene_export_obj
  end interface

end module scenes
