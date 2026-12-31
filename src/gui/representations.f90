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
module representations
  use iso_c_binding
  use types, only: neighstar
  use shapes, only: dl_sphere, dl_cylinder, dl_cylinder_over, dl_string, dl_string_over,&
     dl_plane, dl_triangle, dl_mesh, scene_objects, dl_append, legend_label_len
  use param, only: bohrtoa, maxzat0, atmcov0, mlen, pi, eye
  use grid3mod, only: hscale_num, hscale_linear, hscale_log, hscale_asinh
  use utils, only: iw_cmap_viridis, iw_cmap_rdbu, iw_colormap_lut
  use display, only: scene_display, rep_display
  use systemmod, only: field_ref
  use crystalmod, only: symelem_list, crystal
  use global, only: bondfactor_def, bonddelta_def
  implicit none

  private

  ! default parameters for the representations (all distances in bohr)
  !--> atoms
  real*8, parameter, public :: atomborder_def = 0.05_c_float / bohrtoa ! atom border
  real*8, parameter, public :: atomcovradscale_def = 0.7_c_float ! atomic radius scale factor (covalent)
  real*8, parameter, public :: atomvdwradscale_def = 1.0_c_float ! atomic radius scale factor (vdw)
  real*8, parameter, public :: atomconstantrad_def = 0.4_c_float / bohrtoa ! atomic radius scale factor (vdw)
  real*8, parameter, public :: atomrad_licorice_def = 0.11_c_float / bohrtoa ! atomic radius value (licorice)
  logical, parameter, public :: occ_sectors_def = .true. ! render partial occupancies as sectors
  logical, parameter, public :: fitpoly_def = .true. ! shrink the atoms to fit inside the coordination polyhedra
  !--> bonds
  real*8, parameter, public :: bondrad_def = 0.125d0 / bohrtoa ! bond radius
  real*8, parameter, public :: bondrad_licorice_def = 0.25d0 / bohrtoa ! bond radius (licorice)
  real*8, parameter, public :: bondrad_vdwcontacts_def = 0.15d0 / bohrtoa ! bond radius (vdw contacts)
  real*8, parameter, public :: bondfactor_vdwcontacts_def = 1.0d0 ! bond factor (vdw contacts: cutoff = sum of vdw radii)
  real*8, parameter, public :: bondfactor_hbonds_def = 1.2d0 ! bond factor for H-bonds (cutoff ~ weak H...A max, ~3.2 A for H...O)
  real*8, parameter, public :: hbond_dist_def(2) = (/1.5d0,2.2d0/) / bohrtoa ! H...A distance class boundaries (strong|mod, mod|weak)
  real*8, parameter, public :: hbond_ang_def(2) = (/130d0,170d0/) ! D-H...A angle class boundaries (weak|mod, mod|strong), degrees
  real*8, parameter, public :: hbond_angmin_def = 90d0 ! D-H...A angle below which a contact is not an H-bond (discarded)
  real*8, parameter, public :: bondborder_def = 0.03d0 / bohrtoa ! bond border
  real*8, parameter, public :: bondborder_stickflav_def = 0.025d0 / bohrtoa ! bond border (stick flavor)
  logical, parameter, public :: hbond_classify_def = .false. ! Jeffrey-Steiner H-bond strength classification
  !--> labels
  real*8, parameter, public :: label_scale_def = 0.5d0 ! label size
  real*8, parameter, public :: label_scale_cp_def = 0.15d0 ! label size (critical points)
  !--> unit cell
  real*8, parameter, public :: uc_radius_def = 0.08d0 / bohrtoa ! radius of sticks
  real*8, parameter, public :: uc_radiusinner_def = 0.08d0 / bohrtoa ! radius of inner sticks
  real*8, parameter, public :: uc_innersteplen_def = 1.0d0 / bohrtoa ! length of stipple
  !--> lattice of the Wigner-Seitz cell and lattice vectors objects
  integer, parameter, public :: replat_cell = 0 ! the lattice of the unit cell
  integer, parameter, public :: replat_primitive = 1 ! the lattice of the cell and its centering vectors
  !--> Wigner-Seitz cell
  real*8, parameter, public :: wsalpha_def = 0.3d0 ! face opacity (1 = opaque)
  real*8, parameter, public :: wsedgerad_def = 0.05d0 / bohrtoa ! edge cylinder radius
  real(c_float), parameter, public :: wsface_rgb_def(3) = (/0.55_c_float,0.75_c_float,0.95_c_float/) ! face color
  real(c_float), parameter, public :: wsedge_rgb_def(3) = 0._c_float ! edge color
  !--> surface of a region
  real*8, parameter, public :: surf_alpha_def = 0.6d0 ! opacity (1 = opaque)
  real(c_float), parameter, public :: surf_rgb_def(3) = (/0.55_c_float,0.75_c_float,0.95_c_float/) ! color
  ! the sigma-holes of a sigma-hole surface: a sphere on the surface
  ! at each of them (in another color if the potential is not
  ! positive there), joined to the atom by a line (radii in bohr)
  real(c_float), parameter, public :: sighole_rgb(3) = (/0.85_c_float,0.15_c_float,0.75_c_float/)
  real(c_float), parameter, public :: sighole_rgb_neg(3) = (/0.5_c_float,0.5_c_float,0.5_c_float/)
  real*8, parameter, public :: sighole_rad = 0.3d0
  real*8, parameter, public :: sighole_linerad = 0.04d0
  !--> lattice vectors
  real*8, parameter, public :: latvec_rad_def = 0.3d0 / bohrtoa ! sphere radius
  real(c_float), parameter, public :: latvec_rgb_def(3) = (/0._c_float,1._c_float,168._c_float/255._c_float/) ! sphere color (#00FFA8)
  real(c_float), parameter, public :: latvec_cenrgb_def(3) = (/0.15_c_float,0.35_c_float,0.85_c_float/) ! centering points
  !--> guest system
  real(c_float), parameter, public :: guest_rgb_def(3) = (/0.20_c_float,0.55_c_float,0.95_c_float/) ! color mixed with its own
  !--> special k-points
  real*8, parameter, public :: skp_rad_def = 1.2d0 * latvec_rad_def ! sphere radius (larger than the lattice points, so Gamma shows over the origin)
  real(c_float), parameter, public :: skp_rgb_def(3) = (/1._c_float,0.55_c_float,0.1_c_float/) ! sphere color (#FF8C1A)
  !--> k-path
  real*8, parameter, public :: kpath_rad_def = 0.04d0 / bohrtoa ! arrow shaft radius
  real*8, parameter, public :: kpath_ptrad_def = 0.15d0 / bohrtoa ! point sphere radius
  real(c_float), parameter, public :: kpath_rgb_def(3) = (/0.75_c_float,0.1_c_float,0.1_c_float/) ! arrow and point color
  real*8, parameter, public :: kpath_headr = 5d0 ! arrowhead radius, in shaft radii
  real*8, parameter, public :: kpath_headl = 2.5d0 ! arrowhead length, in arrowhead radii (at most half the arrow)
  real*8, parameter, public :: kpath_selscale = 1.3d0 ! radius of the highlight of the selected or hovered point, in radii of the sphere drawn there
  real(c_float), parameter, public :: kpath_selalpha = 0.7_c_float ! largest opacity of that highlight (it never hides the point)
  !--> axes
  real*8, parameter, public :: axes_length_def = 1.0d0 / bohrtoa ! length of each axis
  real*8, parameter, public :: axes_radius_def = 0.06d0 / bohrtoa ! radius of the axis shafts
  real*8, parameter, public :: axes_conelength_def = 0.30d0 / bohrtoa ! length of the arrow head
  real*8, parameter, public :: axes_coneradius_def = 0.15d0 / bohrtoa ! base radius of the arrow head
  real*8, parameter, public :: axes_winpos_def(2) = (/0.10d0,0.15d0/) ! default axes position relative to window borders
  real*8, parameter, public :: axes_labeldistance_def = 0.2d0 / bohrtoa ! distance between label and arrow head
  real*8, parameter, public :: axes_labelscale_def = 0.3d0 ! label size
  real*8, parameter, public :: axes_winfrac_def = 0.15d0 ! window-anchored axes length as a fraction of the scene radius (auto-scale tuning knob)
  !--> rotation axis
  real*8, parameter, public :: rotaxis_radius_def = 0.05d0 / bohrtoa ! radius of the rotation-axis cylinder
  !--> geometric shapes
  real*8, parameter, public :: arrow_length_def = 2.5d0 / bohrtoa ! length of an arrow (also: vibration arrow of the largest-amplitude atom)
  real*8, parameter, public :: arrow_radius_def = 0.1d0 / bohrtoa ! radius of the arrow shaft
  real*8, parameter, public :: arrow_headr_def = 2.5d0 ! arrowhead radius, in shaft radii
  real*8, parameter, public :: arrow_headl_def = 0.3d0 ! arrowhead length, as a fraction of the arrow
  real(c_float), parameter, public :: shape_rgb_def(3) = (/0.95_c_float,0.45_c_float,0.05_c_float/) ! default shape color
  real(c_float), parameter, public :: shape_alpha_def = 0.5_c_float ! opacity of a newly created shape
  real*8, parameter, public :: shape_size_def = 2d0 / bohrtoa ! size of a newly created shape (radius, cube side)
  real*8, parameter, public :: shape_edge_def = 0.05d0 / bohrtoa ! thickness of the box edges
  real*8, parameter, public :: cone_width_frac = 0.4d0 ! base width (rad) of a new cone, as a fraction of its length
  real*8, parameter, public :: cylinder_width_frac = 0.25d0 ! thickness (rad) of a new cylinder, as a fraction of its length
  real*8, parameter, public :: arrow_headl_width = 1.5d0 ! head length of a new arrow, in arrowhead radii (at most half the arrow)
  real*8, parameter, public :: arrow_headl_auto = 3d0 ! head length of the arrows drawn automatically, in arrowhead radii (at most half the arrow)
  !--> planar shapes (lengths in the NDC of the render buffer: the square
  !    render texture spans -1 to 1 in x and y)
  real(c_float), parameter, public :: planar_rgb_def(3) = (/0.85_c_float,0.10_c_float,0.10_c_float/) ! stroke color
  real(c_float), parameter, public :: planar_fillrgb_def(3) = (/1.00_c_float,0.80_c_float,0.20_c_float/) ! fill color
  real(c_float), parameter, public :: planar_fillalpha_def = 0.35_c_float ! fill opacity
  real*8, parameter, public :: planar_width_def = 0.009d0 ! stroke width (3 pixels in a 670-pixel view)
  real*8, parameter, public :: planar_size_def = 0.15d0 ! half-size of a new ellipse/rectangle
  real*8, parameter, public :: planar_headl_def = 5d0 ! arrowhead length, in stroke widths
  real*8, parameter, public :: planar_headw_def = 4d0 ! arrowhead width, in stroke widths
  real*8, parameter, public :: planar_hatchang_def = 0.25d0 * pi ! hatch angle (45 degrees)
  real*8, parameter, public :: planar_hatchsp_def = 0.03d0 ! distance between hatch lines (10 pixels in a 670-pixel view)
  real*8, parameter, public :: planar_hatchw_def = 0.0045d0 ! width of the hatch lines (1.5 pixels in a 670-pixel view)
  !--> symmetry elements
  real(c_float), parameter, public :: symelem_rgb_def(3) = (/0.85_c_float,0.10_c_float,0.85_c_float/) ! mirror-plane / default color
  real(c_float), parameter, public :: symelem_rgb_glide(3) = (/0.20_c_float,0.70_c_float,0.75_c_float/) ! glide-plane color
  real(c_float), parameter, public :: symelem_alpha = 0.3_c_float ! mirror-plane fill opacity (axes/frames are opaque)
  real*8, parameter, public :: symelem_arrow_radius = 0.07d0 / bohrtoa ! shaft radius
  real*8, parameter, public :: symelem_arrow_headr = 2.4d0 ! arrowhead radius, in shaft radii
  real*8, parameter, public :: symelem_arrow_dashlen = 0.4d0 / bohrtoa ! dash period of the arrow shaft
  real*8, parameter, public :: symelem_margin = 1.05d0 ! expansion of the box the elements are clipped to
  real*8, parameter, public :: symelem_frame_radius = rotaxis_radius_def ! radius of the plane-border cylinders
  real*8, parameter, public :: symelem_axis_radius = 0.15d0 / bohrtoa ! radius of the axis cylinders
  real*8, parameter, public :: symelem_point_radius = 0.20d0 / bohrtoa ! radius of the inversion-center spheres
  real*8, parameter, public :: symelem_order_fat = 0.3d0 ! axis radius growth per unit of rotation order
  ! per-order axis colors (used when nonzero; otherwise symelem_rgb_def)
  real(c_float), parameter, public :: symelem_rgb_order(3,2:6) = reshape((/&
     0.85_c_float,0.10_c_float,0.10_c_float,&   ! 2-fold: red
     0.10_c_float,0.65_c_float,0.10_c_float,&   ! 3-fold: green
     0.10_c_float,0.30_c_float,0.90_c_float,&   ! 4-fold: blue
     0.00_c_float,0.00_c_float,0.00_c_float,&   ! 5-fold: (unused, default)
     0.90_c_float,0.45_c_float,0.05_c_float/),& ! 6-fold: orange
     shape(symelem_rgb_order))
  !--> text annotations
  integer, parameter, public :: textpos_screen = 0 ! anchored to a viewport position
  integer, parameter, public :: textpos_point = 1 ! at a 3D position in the system
  integer, parameter, public :: textpos_atom = 2 ! tied to an atom (cell atom + lattice vector)
  integer, parameter, public :: textpos_bond = 3 ! tied to a bond (two atom images)

  !--> axes placement (rep_axes%placement)
  integer, parameter, public :: axplace_scene = 0 ! at their origin, in the scene
  integer, parameter, public :: axplace_window = 1 ! anchored at a fixed window position
  real*8, parameter, public :: text_scale_def = label_scale_def ! text size (same semantics as labels)
  real*8, parameter, public :: text_winpos_def(2) = (/0.5d0,0.85d0/) ! default viewport position (near top-center)
  !--> coordination polyhedra
  real*8, parameter, public :: polyalpha_def = 0.75d0 ! face opacity (1 = opaque)
  real*8, parameter, public :: polyedgerad_def = 0.06d0 / bohrtoa ! edge cylinder radius
  real*8, parameter, public :: polycoplanar_def = 0.1d0 ! coplanarity tolerance for the planar-polygon path
  real(c_float), parameter, public :: polyface_rgb_def(3) = 0._c_float ! face color (when not using the central atom color)
  real(c_float), parameter, public :: polyedge_rgb_def(3) = 0._c_float ! edge color (when not using the central atom color)
  logical, parameter, public :: poly_usecentercolor_def = .true. ! faces take the central atom color
  logical, parameter, public :: poly_usecentercolor_edge_def = .false. ! edges take the central atom color
  logical, parameter, public :: poly_showcorners_def = .true. ! also draw the corner atoms outside the selection
  real*8, parameter, public :: poly_centerfit = 0.9d0 ! the center atom is drawn at most this fraction of the polyhedron inradius
  real*8, parameter, public :: poly_centerfit_min = 0.35d0 ! ... but never smaller than this fraction of its own radius
  !--> legend (lengths in the NDC of the render buffer, like the planar shapes)
  integer, parameter, public :: legcorner_topleft = 0
  integer, parameter, public :: legcorner_topright = 1
  integer, parameter, public :: legcorner_bottomleft = 2
  integer, parameter, public :: legcorner_bottomright = 3
  character(len=*,kind=c_char), parameter, public :: legcorner_combostr = &
     "Top left" // c_null_char // "Top right" // c_null_char //&
     "Bottom left" // c_null_char // "Bottom right" // c_null_char
  real*8, parameter, public :: legend_textheight = 0.055d0 ! height of a line of text at size 1
  real(c_float), parameter, public :: legend_textrgb_def(3) = 0._c_float ! text color
  real(c_float), parameter, public :: legend_bgrgb_def(3) = 1._c_float ! box background color
  real(c_float), parameter, public :: legend_bgalpha_def = 0.85_c_float ! box background opacity
  real(c_float), parameter, public :: legend_borderrgb_def(3) = 0._c_float ! box border color
  !--> scale bar (lengths in the NDC of the render buffer, like the legend)
  integer, parameter, public :: scaleunit_angstrom = 0
  integer, parameter, public :: scaleunit_bohr = 1
  integer, parameter, public :: scaleunit_nm = 2
  integer, parameter, public :: scaleunit_pm = 3
  character(len=*,kind=c_char), parameter, public :: scaleunit_combostr = &
     "Å" // c_null_char // "bohr" // c_null_char // "nm" // c_null_char // "pm" // c_null_char
  character(len=4), parameter, public :: scaleunit_symbol(0:3) = (/"Å  ","bohr","nm  ","pm  "/)
  real*8, parameter, public :: scaleunit_tobohr(0:3) = (/1d0/bohrtoa, 1d0, 10d0/bohrtoa, 0.01d0/bohrtoa/)
  integer, parameter, public :: scalepos_custom = 4 ! placement: at winpos (after the legcorner_* corners)
  character(len=*,kind=c_char), parameter, public :: scalepos_combostr = &
     legcorner_combostr // "Custom" // c_null_char
  real*8, parameter, public :: scalebar_winpos_def(2) = (/0.5d0,0.1d0/) ! default custom position
  integer, parameter, public :: scalebar_text_len = 64 ! length of the custom text
  real*8, parameter, public :: scalebar_width_def = 0.009d0 ! line width (3 pixels in a 670-pixel view)
  real(c_float), parameter, public :: scalebar_rgb_def(3) = 0._c_float ! line color
  real(c_float), parameter, public :: scalebar_textrgb_def(3) = 0._c_float ! text color
  !--> color bar (lengths in the NDC of the render buffer, like the legend)
  real*8, parameter, public :: colorbar_winpos_def(2) = (/0.9d0,0.5d0/) ! default custom position
  real*8, parameter, public :: colorbar_length_def = 0.5d0 ! length of the strip (fraction of the view side)
  real*8, parameter, public :: colorbar_thick_def = 0.04d0 ! thickness of the strip
  integer, parameter, public :: colorbar_nticks_def = 5 ! number of tick values (with the two ends)
  integer, parameter, public :: colorbar_nticks_max = 21 ! most tick values
  integer, parameter, public :: colorbar_text_len = 64 ! length of the custom title
  integer, parameter, public :: colorbar_title_max = 100 ! longest title, in bytes (the text buffer holds 128 glyphs)
  integer, parameter, public :: colorbar_ncol = 64 ! colors sampled from the colormap for the strip
  real(c_float), parameter, public :: colorbar_textrgb_def(3) = 0._c_float ! text color
  real(c_float), parameter, public :: colorbar_borderrgb_def(3) = 0._c_float ! border and tick color
  !--> measurements
  real*8, parameter, public :: measure_rad_def = 0.04d0 / bohrtoa ! radius of the measurement segments/edges
  real*8, parameter, public :: measure_sectorrad_def = 1.2d0 / bohrtoa ! radius of the angle/dihedral sectors
  real*8, parameter, public :: measure_planealpha_def = 0.4d0 ! opacity of the dihedral planes
  real*8, parameter, public :: measure_planeext_def = 0.1d0 ! fractional extension of the dihedral planes beyond the atoms
  real*8, parameter, public :: measure_sectoralpha_def = 0.5d0 ! opacity of the angle/dihedral sectors
  real*8, parameter, public :: measure_textscale_def = 0.75d0 ! size of the numeric labels
  real*8, parameter, public :: measure_dashlen_def = 0.15d0 / bohrtoa ! dash period for dashed segments
  integer, parameter, public :: measure_ndeclen_def = 3 ! decimal places for distances (angstrom)
  integer, parameter, public :: measure_ndecang_def = 1 ! decimal places for angles (degrees)
  real(c_float), parameter, public :: measure_rgb_dist_def(3) = (/0.90_c_float,0.65_c_float,0.10_c_float/) ! distance color (gold)
  real(c_float), parameter, public :: measure_rgb_ang_def(3) = (/0.10_c_float,0.65_c_float,0.85_c_float/) ! angle color (cyan)
  real(c_float), parameter, public :: measure_rgb_dih_def(3) = (/0.90_c_float,0.30_c_float,0.60_c_float/) ! dihedral color (pink)
  !--> isosurfaces
  integer, parameter, public :: iso_nlevel = 4 ! number of named coarseness levels (0 = native; 1..nlevel, set level)
  real*8, parameter, public :: iso_level_ptsang(iso_nlevel) = (/2d0,5d0,10d0,20d0/) ! points/ang of the named levels (iso_level_optstr and iso_level_tipstr_custom follow it)
  integer, parameter, public :: iso_level_custom = iso_nlevel + 1 ! level index for a custom grid
  integer, parameter, public :: iso_custom_npts = 0 ! custom grid given as the number of points per axis
  integer, parameter, public :: iso_custom_ptsang = 1 ! custom grid given as a resolution (points/ang)
  character(len=*), parameter, public :: iso_custom_mode_optstr = &
     "Points"//c_null_char//"Resolution"//c_null_char ! how a custom grid is given
  character(len=*), parameter, public :: iso_custom_mode_tipstr = &
     "The number of points along each axis of the region"//c_null_char//&
     "The density of points (points per Å); the number of points follows from the region"//&
     c_null_char ! descriptions of iso_custom_mode_optstr
  real*8, parameter, public :: iso_ptsang_min = 0.05d0 ! bounds of a custom resolution (points/ang)
  real*8, parameter, public :: iso_ptsang_max = 100d0
  integer, parameter, public :: iso_level_def = 2 ! default named level (medium)
  integer, public :: iso_defaultlevel = iso_level_def ! preference: level for newly created isosurfaces
  integer, parameter, public :: iso_npts_custom_min = 2 ! minimum points per axis (custom level)
  integer, parameter, public :: iso_npts_custom_max = 512 ! maximum points per axis (custom level)
  integer, parameter, public :: iso_maxpts_total = 4000000 ! total-points cap (~32 MB of cached samples); coarsen uniformly above it
  integer, parameter, public :: iso_npts_axmin = 16 ! per-axis minimum number of points
  real*8, parameter, public :: iso_autogrid_secs = 2d0 ! sampling-time budget of the grid a new isosurface picks for itself (s)
  character(len=*), parameter, public :: iso_level_optstr = &
     "Coarse (2 pts/Å)"//c_null_char//"Medium (5 pts/Å)"//c_null_char//&
     "Fine (10 pts/Å)"//c_null_char//"Very fine (20 pts/Å)"//c_null_char ! named levels
  character(len=*), parameter, public :: iso_level_optstr_custom = &
     iso_level_optstr//"Custom"//c_null_char ! named levels plus custom
  character(len=*), parameter, public :: iso_level_tipstr_custom = &
     "Fast, and a rough surface"//c_null_char//&
     "The default"//c_null_char//&
     "A smoother surface"//c_null_char//&
     "The smoothest surface; slow in large regions"//c_null_char//&
     "A grid of your choice: the number of points along each axis, or a density of points"//&
     c_null_char ! descriptions of iso_level_optstr_custom (the named levels are coarsened above
                 ! iso_maxpts_total points)
  integer, parameter, public :: iso_region_cell = 0 ! region modes: whole unit cell (native level allowed; periodic in crystals)
  integer, parameter, public :: iso_region_frac = 1 ! cell-aligned box between fractional points x0 and x1 (crystals)
  integer, parameter, public :: iso_region_ortho = 2 ! axis-aligned Cartesian box between corners x0 and x1 (ang)
  integer, parameter, public :: iso_region_parallel = 3 ! origin x0 plus edge endpoints x1, x2, x3 (ang)
  integer, parameter, public :: iso_region_simplebox = 4 ! axis-aligned box: center x0, half-lengths x1 (ang; molecules)
  integer, parameter, public :: iso_region_cube = 5 ! cube: center x0, half-length x(1,1) (ang; molecules)
  integer, parameter, public :: iso_region_bbox = 6 ! bounding box of the atoms plus a buffer x(1,1) (ang; molecules)
  integer, parameter, public :: iso_region_NUM = 6 ! highest region mode
  integer, parameter, public :: iso_knd_cry = 1 ! display names, by mode and system kind (1 = crystal, 2 = molecule)
  integer, parameter, public :: iso_knd_mol = 2
  character(len=33), parameter, public :: iso_region_name(0:iso_region_NUM,2) = &
     reshape((/ character(len=33) :: &
     "Unit Cell", "Cell fractions", "Box (2 corners)",&
     "Parallelepiped (origin + 3 sides)", "", "", "",&
     "Cell", "", "Box (2 corners)", "Parallelepiped (origin + 3 sides)",&
     "Box (center + 3 half-lengths)", "Cube (center + half-length)",&
     "Expanded bounding box" /),(/iso_region_NUM+1,2/))
  ! one-line explanation of each mode, for the editor's tooltip. Kind-
  ! independent, unlike the names: every mode whose meaning differs between
  ! a crystal and a molecule is offered to only one of the two anyway
  character(len=64), parameter, public :: iso_region_desc(0:iso_region_NUM) = &
     (/ character(len=64) :: &
     "The whole cell (in a molecule, the box built around it)",&
     "A cell-aligned box between two points in fractional coordinates",&
     "An axis-aligned box between two Cartesian corners",&
     "An origin and the endpoints of the three edges",&
     "A center and a half-length along each axis",&
     "A center and a half-length",&
     "The box bounding the atoms, grown by a buffer on every side" /)
  integer, parameter, public :: iso_region_modes_cry(4) = (/iso_region_cell,&
     iso_region_frac,iso_region_ortho,iso_region_parallel/) ! region modes offered to each system kind
  integer, parameter, public :: iso_region_modes_mol(6) = (/iso_region_bbox,&
     iso_region_cell,iso_region_ortho,iso_region_parallel,iso_region_simplebox,&
     iso_region_cube/)
  real*8, parameter, public :: iso_bbox_buffer_def = 5d0 ! default buffer around the bounding box (ang)
  real*8, parameter, public :: iso_isoval_def = 0.1d0 ! default isovalue when no field statistics are available (a.u.)
  real*8, parameter, public :: iso_isoval_mo = 0.02d0 ! default isovalue for molecular orbitals (a.u.; the convention across molecular viewers)
  real*8, parameter, public :: iso_isoval_dens = 1d-3 ! default-isovalue policy: conventional molecular density contour (a.u.; same as SIGMAHOLE)
  real*8, parameter, public :: iso_isoval_ae = 1d-2 ! default-isovalue policy: all-electron grid densities (a.u.)
  real*8, parameter, public :: iso_qcharge_def = 0.9d0 ! fraction of the |f| integral enclosed by the default level
  real*8, parameter, public :: iso_spikeratio = 10d0 ! max|f|/mean|f| above which the field is spike-dominated
  integer, parameter, public :: iso_nhist = 96 ! bins of the value histogram shown in the editor
  character(len=8), parameter, public :: iso_hscale_name(hscale_num) = &
     (/ character(len=8) :: "Linear", "Log", "arcsinh" /) ! names of the histogram axis scales
  integer, parameter, public :: iso_hscale_y(2) = (/hscale_linear, hscale_log/) ! count axis scales
  real(c_float), parameter, public :: iso_alpha_def = 0.75_c_float ! default opacity
  integer, parameter, public :: iso_npalette = 8 ! number of palette colors
  real(c_float), parameter, public :: iso_rgb_palette(3,iso_npalette) = reshape((/&
     0.30_c_float,0.55_c_float,0.90_c_float,& ! blue
     0.90_c_float,0.45_c_float,0.15_c_float,& ! orange
     0.25_c_float,0.70_c_float,0.35_c_float,& ! green
     0.85_c_float,0.25_c_float,0.25_c_float,& ! red
     0.60_c_float,0.35_c_float,0.80_c_float,& ! purple
     0.20_c_float,0.75_c_float,0.80_c_float,& ! cyan
     0.90_c_float,0.75_c_float,0.20_c_float,& ! yellow
     0.90_c_float,0.45_c_float,0.70_c_float/),& ! pink
     (/3,iso_npalette/))
  real(c_float), parameter, public :: iso_rgb_def(3) = iso_rgb_palette(:,1) ! color of the first isosurface
  real(c_float), parameter, public :: iso_rgb_tol = 0.05_c_float ! two colors closer than this count as the same
  integer, parameter, public :: iso_map_color = 0 ! isosurface color: a single color for the whole surface
  integer, parameter, public :: iso_map_field = 1 ! the values of another field, through a colormap
  integer, parameter, public :: iso_map_expr = 2 ! the values of an arithmetic expression
  character(len=*), parameter, public :: iso_map_optstr = &
     "Color"//c_null_char//"Field map"//c_null_char//"Expression"//c_null_char ! in iso_map_* order
  integer, parameter, public :: iso_explen = 255 ! length of the expression that colors a surface
  integer, parameter, public :: iso_cmap_seq = iw_cmap_viridis ! colormap from utils (iw_cmap_*)
  integer, parameter, public :: iso_cmap_div = iw_cmap_rdbu
  integer, parameter, public :: iso_nlut = 256 ! entries of the colormap look-up table
  real(c_float), parameter, public :: iso_rgb_invalid(3) = 0.5_c_float ! color of a vertex outside the map field
  real(c_float), parameter, public :: iso_rgb_hl(3) = (/1._c_float,0.5_c_float,0._c_float/) ! highlighted group

  integer, parameter, public :: atomcolor_atprop = 3 ! atom color type: an atomic property, through a colormap

  !> Draw style for atoms (geometry-dependent parameters)
  type atom_geom_style
     logical :: isinit = .false. ! whether the style is intialized
     integer :: rev = -1 ! geometry revision of the system it was made for (sysconf%rev_geometry)
     integer :: type ! atom style type (attlisttype_* in systems module)
     integer :: ntype = 0 ! number of entries in the style type (atoms or molecules)
     real(c_float), allocatable :: rgb(:,:) ! color (3,ntype)
     real*8, allocatable :: rad(:) ! radius (ntype)
     integer :: rev_atprop = -1 ! atomic properties of the system the colors are for (atprop%rev; color type atomcolor_atprop)
     logical :: mapped = .false. ! the colors are the values of an atomic property through the colormap of the object
   contains
     procedure :: reset => atom_style_reset
     procedure :: reset_colors => atom_style_reset_colors
     procedure :: rows_for => atom_style_rows_for ! the rows of some cell atoms (cell-atom rows if needed)
     procedure :: split_celatoms => atom_style_split_celatoms ! one row per cell atom
     procedure :: end => atom_style_end
  end type atom_geom_style
  public :: atom_geom_style

  !> Draw style for molecules (geometry-dependent parameters)
  type mol_geom_style
     logical :: isinit = .false. ! whether the style is intialized
     integer :: rev = -1 ! bonding revision of the system it was made for (sysconf%rev_rebond)
     integer :: ntype = 0 ! number of entries in the style type (atoms or molecules)
     real(c_float), allocatable :: tint_rgb(:,:) ! tint color (3,ntype)
     real*8, allocatable :: scale_rad(:) ! scale radius (ntype)
   contains
     procedure :: reset => mol_style_reset
     procedure :: end => mol_style_end
  end type mol_geom_style
  public :: mol_geom_style

  !> Draw style for bonds (geometry-dependent parameters)
  type bond_geom_style
     logical :: isinit = .false. ! whether the style is intialized
     integer :: rev = -1 ! geometry revision of the system the neighbor stars are for (sysconf%rev_geometry)
     integer :: rev_nstar = -1 ! bonding revision of the system's stars they copy (sysconf%rev_rebond; use_sys_nstar)
     logical :: use_sys_nstar = .true. ! whether this is using the system's neighbor star
     logical, allocatable :: shown(:,:) ! by-species bond shown flags (nspc,nspc)
     integer, allocatable :: spcz(:) ! atomic numbers of the species shown is for (nspc)
     type(neighstar), allocatable :: nstar(:) ! the neighbor star
   contains
     procedure :: generate_neighstars
     procedure :: copy_neighstars_from_system
     procedure :: refresh_nstar => bond_style_refresh_nstar
     procedure :: reset => bond_style_reset
     procedure :: end => bond_style_end
  end type bond_geom_style
  public :: bond_geom_style

  integer, parameter, public :: labeltype_atprop = 9 ! label type: an atomic property (a charge, a moment)
  integer, parameter, public :: label_apdec_max = 8 ! the most decimals of an atomic property label

  !> Draw style for labels (geometry-dependent parameters)
  type label_geom_style
     logical :: isinit = .false. ! whether the style is intialized
     integer :: rev = -1 ! geometry revision of the system it was made for (sysconf%rev_geometry)
     integer :: ntype = 0 ! number of entries in the style type (atoms or molecules)
     logical, allocatable :: shown(:) ! whether it is shown (ntype)
     character*32, allocatable :: str(:) ! text
     integer :: rev_atprop = -1 ! atomic properties of the system the texts are for (atprop%rev; label type labeltype_atprop)
     ! critical points of field cpfield (non-nuclear): rows by CP type
     ! (label type 0), by cell CP (2,3; row j is cpcel(ncel+j)), or by
     ! symmetry-unique CP (1,4,8; row j is cp(nneq+j)); none for the
     ! other types. Reset separately, when the CP list may have changed
     ! (lastchange_cplist) or the field changes.
     real*8 :: timelastreset_cp = 0d0 ! time the CP rows were last reset
     integer :: cpfield = -1 ! field whose CPs the rows are for
     integer :: ncp = 0 ! number of CP rows
     integer, allocatable :: cptyp(:) ! CP type (typind, 0..3) of each row
     logical, allocatable :: cpshown(:) ! whether it is shown (ncp)
     character*32, allocatable :: cpstr(:) ! text (ncp)
   contains
     procedure :: reset => label_style_reset
     procedure :: reset_cps => label_style_reset_cps
     procedure :: atprop_text => label_style_atprop_text ! the texts of the atomic property labels, again
     procedure :: end => label_style_end
  end type label_geom_style
  public :: label_geom_style

  !> Draw style for coordination polyhedra (geometry-dependent parameters).
  !> Centers are enumerated by atom-list type (species/nneq/ncel/...). For each
  !> center type, the style records whether it is shown, which species act as
  !> polyhedron corners, and the min/max center-corner distance window.
  type coordpoly_geom_style
     logical :: isinit = .false. ! whether the style is intialized
     integer :: rev = -1 ! geometry revision of the system it was made for (sysconf%rev_geometry)
     integer :: type = 0 ! center atom-list type (atlisttype_* in systems module; 0 = unset)
     integer :: ntype = 0 ! number of center types
     logical, allocatable :: shown(:) ! draw polyhedra for this center type (ntype)
     logical, allocatable :: corner(:,:) ! species j is a corner of center type i (nspc,ntype)
     real*8, allocatable :: dmin(:) ! min center-corner distance per center type (ntype, bohr)
     real*8, allocatable :: dmax(:) ! max center-corner distance per center type (ntype, bohr)
   contains
     procedure :: alloc => coordpoly_style_alloc
     procedure :: reset => coordpoly_style_reset
     procedure :: rows_for => coordpoly_style_rows_for ! the rows of some cell atoms (cell-atom rows if needed)
     procedure :: end => coordpoly_style_end
  end type coordpoly_geom_style
  public :: coordpoly_geom_style

  !> Draw style for symmetry elements (geometry-dependent parameters).
  type symelem_style
     logical :: isinit = .false. ! whether the style is intialized
     integer :: rev = -1 ! geometry revision of the system it was made for (sysconf%rev_geometry)
     type(symelem_list) :: se ! the element types (kind/order/dir/label/dirlabel)
     logical, allocatable :: shown(:) ! per-type on/off (se%ntype)
     ! transient items: draw the elements of these symmetry operations instead
     ! of the whole (visibility-filtered) element list
     integer :: nop = 0 ! number of selected operations (0 = all elements)
     integer, allocatable :: iop(:) ! the selected operations (nop)
   contains
     procedure :: reset => symelem_style_reset
     procedure :: end => symelem_style_end
  end type symelem_style
  public :: symelem_style

  ! types of representations
  integer, parameter, public :: reptype_none = 0
  integer, parameter, public :: reptype_atoms = 1 ! atoms (spheres)
  integer, parameter, public :: reptype_unitcell = 2 ! unit cell
  integer, parameter, public :: reptype_axes = 3 ! cartesian/crystallographic axes gizmo
  integer, parameter, public :: reptype_symelem = 4 ! symmetry element
  integer, parameter, public :: reptype_text = 5 ! user text annotations
  integer, parameter, public :: reptype_measure = 6 ! measurements (distances/angles/dihedrals)
  integer, parameter, public :: reptype_shapes = 7 ! list of geometric shapes
  integer, parameter, public :: reptype_isosurface = 8 ! isosurface of a scalar field
  integer, parameter, public :: reptype_bonds = 9 ! bonds (cylinders)
  integer, parameter, public :: reptype_labels = 10 ! atom labels
  integer, parameter, public :: reptype_polyhedra = 11 ! coordination polyhedra
  integer, parameter, public :: reptype_cps = 12 ! critical points of a scalar field
  integer, parameter, public :: reptype_gpaths = 13 ! gradient paths (bond paths) of a scalar field
  integer, parameter, public :: reptype_planar = 14 ! list of planar shapes (screen coordinates)
  integer, parameter, public :: reptype_legend = 15 ! legend of the atomic species
  integer, parameter, public :: reptype_scalebar = 16 ! scale bar
  integer, parameter, public :: reptype_colorbar = 17 ! color bar of a colored isosurface or of atoms colored by a property
  integer, parameter, public :: reptype_slice = 18 ! colored map of a field on a plane ("Plane Map" in
                                                   ! the UI, "planemap" in the scene files)
  integer, parameter, public :: reptype_wscell = 19 ! Wigner-Seitz cell of the lattice
  integer, parameter, public :: reptype_latvec = 20 ! spheres at the lattice points
  ! reciprocal-space kinds: their objects live in the reciprocal-space
  ! scene of a crystal only, and the real-space kinds in the real-space
  ! scene only (reptype_is_recip)
  integer, parameter, public :: reptype_bz = 21 ! Brillouin zone (WS cell of the reciprocal lattice)
  integer, parameter, public :: reptype_reclat = 22 ! spheres at the reciprocal lattice points
  integer, parameter, public :: reptype_reccell = 23 ! reciprocal cell (a*, b*, c*)
  integer, parameter, public :: reptype_recaxes = 24 ! reciprocal axes gizmo (a*, b*, c*)
  integer, parameter, public :: reptype_skpoints = 25 ! special k-points of the Brillouin zone (HPKOT)
  integer, parameter, public :: reptype_kpath = 26 ! path through k-points (band structure path)
  ! (a real-space kind)
  integer, parameter, public :: reptype_guest = 27 ! atoms and bonds of another system (the guest)
  integer, parameter, public :: reptype_surface = 28 ! surface of a region of the atomic properties, as a triangle
                                                     ! mesh ("Basin Surface" in the UI, "surface" in the scene files)
  integer, parameter, public :: reptype_NUM = 28

  ! representation flavors
  integer, parameter, public :: repflavor_unknown = 0
  integer, parameter, public :: repflavor_atoms_basic = 1
  integer, parameter, public :: repflavor_atoms_licorice = 2
  integer, parameter, public :: repflavor_bonds_basic = 3
  integer, parameter, public :: repflavor_bonds_sticks = 4
  integer, parameter, public :: repflavor_bonds_licorice = 5
  integer, parameter, public :: repflavor_bonds_vdwcontacts = 6
  integer, parameter, public :: repflavor_bonds_hbonds = 7
  integer, parameter, public :: repflavor_labels_basic = 8
  integer, parameter, public :: repflavor_polyhedra_basic = 9
  integer, parameter, public :: repflavor_unitcell_basic = 10
  integer, parameter, public :: repflavor_axes = 11
  integer, parameter, public :: repflavor_symelem = 12
  integer, parameter, public :: repflavor_text = 13
  integer, parameter, public :: repflavor_measure = 14
  integer, parameter, public :: repflavor_shapes = 15
  integer, parameter, public :: repflavor_isosurface = 16
  integer, parameter, public :: repflavor_cps = 17
  integer, parameter, public :: repflavor_gpaths = 18
  integer, parameter, public :: repflavor_planar = 19
  integer, parameter, public :: repflavor_legend = 20
  integer, parameter, public :: repflavor_scalebar = 21
  integer, parameter, public :: repflavor_colorbar = 22
  integer, parameter, public :: repflavor_slice = 23
  integer, parameter, public :: repflavor_wscell = 24
  integer, parameter, public :: repflavor_latvec = 25
  integer, parameter, public :: repflavor_bz = 26
  integer, parameter, public :: repflavor_reclat = 27
  integer, parameter, public :: repflavor_reccell = 28
  integer, parameter, public :: repflavor_recaxes = 29
  integer, parameter, public :: repflavor_skpoints = 30
  integer, parameter, public :: repflavor_kpath = 31
  integer, parameter, public :: repflavor_guest = 32
  integer, parameter, public :: repflavor_surface = 33
  integer, parameter, public :: repflavor_sigsurface = 34 ! the surface with the sigma-holes of an atom
  integer, parameter, public :: repflavor_NUM = 34

  ! predefined drawing styles: the atoms object and the bonds object that
  ! each style is made of, which together give the structure a familiar
  ! look (repflavor_unknown = the style has no object of that kind)
  integer, parameter, public :: repstyle_ballandstick = 1
  integer, parameter, public :: repstyle_licorice = 2
  integer, parameter, public :: repstyle_sticks = 3
  integer, parameter, public :: repstyle_NUM = 3
  integer, parameter, public :: repstyle_atomflavor(repstyle_NUM) = &
     (/repflavor_atoms_basic, repflavor_atoms_licorice, repflavor_unknown/)
  integer, parameter, public :: repstyle_bondflavor(repstyle_NUM) = &
     (/repflavor_bonds_basic, repflavor_bonds_licorice, repflavor_bonds_sticks/)

  ! kind of the objects of each flavor (reptype_none for repflavor_unknown)
  integer, parameter, public :: repflavor_type(0:repflavor_NUM) = (/reptype_none,&
     reptype_atoms, reptype_atoms, reptype_bonds, reptype_bonds, reptype_bonds, reptype_bonds,&
     reptype_bonds, reptype_labels, reptype_polyhedra, reptype_unitcell, reptype_axes,&
     reptype_symelem, reptype_text, reptype_measure, reptype_shapes, reptype_isosurface,&
     reptype_cps, reptype_gpaths, reptype_planar, reptype_legend, reptype_scalebar,&
     reptype_colorbar, reptype_slice, reptype_wscell, reptype_latvec, reptype_bz, reptype_reclat,&
     reptype_reccell, reptype_recaxes, reptype_skpoints, reptype_kpath, reptype_guest,&
     reptype_surface, reptype_surface/)

  ! default name of an object, by flavor (each flavor belongs to exactly
  ! one kind, so this is also the name of the kind for its basic flavor)
  character(len=18), parameter, public :: repflavor_name(0:repflavor_NUM) = (/&
     "                  ",& ! repflavor_unknown
     "Atoms             ",& ! repflavor_atoms_basic
     "Licorice Atoms    ",& ! repflavor_atoms_licorice
     "Bonds             ",& ! repflavor_bonds_basic
     "Sticks            ",& ! repflavor_bonds_sticks
     "Licorice Bonds    ",& ! repflavor_bonds_licorice
     "VdW Contacts      ",& ! repflavor_bonds_vdwcontacts
     "Hydrogen Bonds    ",& ! repflavor_bonds_hbonds
     "Labels            ",& ! repflavor_labels_basic
     "Polyhedra         ",& ! repflavor_polyhedra_basic
     "Unit Cell         ",& ! repflavor_unitcell_basic
     "Axes              ",& ! repflavor_axes
     "Symmetry elements ",& ! repflavor_symelem
     "Text              ",& ! repflavor_text
     "Measurements      ",& ! repflavor_measure
     "3D Shapes         ",& ! repflavor_shapes
     "Isosurface        ",& ! repflavor_isosurface
     "Critical Points   ",& ! repflavor_cps
     "Gradient Paths    ",& ! repflavor_gpaths
     "2D Drawing        ",& ! repflavor_planar
     "Legend            ",& ! repflavor_legend
     "Scale Bar         ",& ! repflavor_scalebar
     "Color Bar         ",& ! repflavor_colorbar
     "Plane Map         ",& ! repflavor_slice
     "Wigner-Seitz Cell ",& ! repflavor_wscell
     "Lattice Vectors   ",& ! repflavor_latvec
     "Brillouin Zone    ",& ! repflavor_bz
     "Lattice Vectors   ",& ! repflavor_reclat
     "Reciprocal Cell   ",& ! repflavor_reccell
     "Reciprocal Axes   ",& ! repflavor_recaxes
     "Special Points    ",& ! repflavor_skpoints
     "K-Path            ",& ! repflavor_kpath
     "Other System      ",& ! repflavor_guest
     "Basin Surface     ",& ! repflavor_surface
     "Sigma-Hole Surface"/) ! repflavor_sigsurface

  !> Atom display options (all atom-based kinds; drawn by reptype_atoms,
  !> and the colors/radii used by the other kinds; accessed as r%atoms%...)
  type rep_atoms
     type(atom_geom_style) :: style ! atom styles (geometry-dependent)
     integer(c_int) :: radii_type ! option to reset radii: 0=covalent,1=vdw,2=constant
     real*8 :: radii_scale ! reset radii, scale factor
     real*8 :: radii_value ! reset radii, constant value (default: same as bond radius for licorice)
     integer(c_int) :: color_type ! option to reset colors: 0=current,1=jmlcol,2=jmlcol2,3=an atomic property (atomcolor_atprop)
     ! color type atomcolor_atprop (see atoms_atprop_colors)
     character(len=10) :: apname = "Charge" ! the property (systems, atprop_names)
     integer :: icmap = iso_cmap_div ! colormap (index into iw_cmap_name)
     logical :: icmap_auto = .true. ! colormap follows the values (sequential/diverging) until the user picks one
     real*8 :: maprange(2) = (/-1d0,1d0/) ! values at the two ends of the colormap
     logical :: maprange_auto = .true. ! range follows the values of the atoms until the user sets it
     real*8 :: border_size ! atom border size
     real(c_float) :: border_rgb(3) ! atom border color
     logical :: occ_sectors ! render partial occupancies as sectors
     real(c_float) :: occ_empty_rgb(3) ! color of the empty (unoccupied) sector
     logical :: fitpoly ! shrink the atoms at the polyhedra centers to fit inside them
  end type rep_atoms
  public :: rep_atoms

  !> Bond display options (reptype_bonds; accessed as r%bonds%...)
  type rep_bonds
     type(bond_geom_style) :: style ! bond styles (geometry-dependent)
     real*8 :: atmrad(0:maxzat0) = atmcov0 ! per-species covalent radii for bonding (bohr)
     real*8 :: bfactor = bondfactor_def ! bond factor for non-metal bonding
     real*8 :: bdelta = bonddelta_def ! bond delta for metal bonding (bohr)
     integer(c_int) :: color_style ! bond style (0=single color, 1=two colors)
     real*8 :: rad ! radius
     real*8 :: border_size ! bond border size
     real(c_float) :: border_rgb(3) ! bond border color
     real(c_float) :: rgb(3) ! color
     integer(c_int) :: order ! order (0=dashed,1=single,2=double,3=triple,4=ordcon value)
     integer(c_int) :: imol ! molecular connections (0=any,1=intramol,2=intermol)
     logical :: bothends ! if true, both atoms need to be drawn to draw the bond
     logical :: hbond_classify = hbond_classify_def ! Jeffrey-Steiner hydrogen-bond strength classification
     real(c_float) :: hbond_rgb(3,3) = reshape((/& ! per-class colors
        0.00_c_float,0.00_c_float,1.00_c_float,&  ! strong: blue
        0.00_c_float,0.70_c_float,0.00_c_float,&  ! moderate: green
        1.00_c_float,0.00_c_float,0.00_c_float/),(/3,3/)) ! weak: red
     real*8 :: hbond_dist(2) = hbond_dist_def ! H...A distance class boundaries (strong|mod, mod|weak), bohr
     real*8 :: hbond_ang(2) = hbond_ang_def ! D-H...A angle class boundaries (weak|mod, mod|strong), degrees
  end type rep_bonds
  public :: rep_bonds

  !> Label display options (reptype_labels; accessed as r%labels%...)
  type rep_labels
     type(label_geom_style) :: style ! label styles (geometry-dependent)
     integer(c_int) :: type ! 0=atom-symbol, 1=atom-name, 2=cel-atom, 3=cel-atom+lvec, 4=neq-atom, 5=spc, 6=Z, 7=mol, 8=wyckoff, 9=atomic property (labeltype_atprop)
     character(len=10) :: apname = "Charge" ! labeltype_atprop: the property (systems, atprop_names)
     integer(c_int) :: apdec = 2 ! labeltype_atprop: the decimals of the value
     real*8 :: scale ! scale for the labels (atoms)
     real*8 :: scale_cp ! scale for the labels (critical points)
     real(c_float) :: rgb(3) ! color of the labels
     logical :: const_size ! whether labels scale with objects or are constant size
     real*8 :: offset(3) ! offset of the label
     type(field_ref) :: fref ! field whose critical points are labeled
  end type rep_labels
  public :: rep_labels

  !> Unit cell display options (reptype_unitcell; accessed as r%uc%...)
  type rep_unitcell
     logical :: inner ! display inner cylinders
     logical :: coloraxes ! color the axes (x=red,y=green,z=blue)
     logical :: vaccutsticks ! cut sticks in systems with vacuum
     real*8 :: radius ! cylinder radius
     real*8 :: radiusinner ! cylinder radius (inner)
     real(c_float) :: rgb(3) ! cylinder colors
     real*8 :: innersteplen ! number of subdivisions for the inner sticks
     logical :: innerstipple ! stippled lines for the inner lines
     real*8 :: origin(3) ! translation of the drawn cell (fractional)
  end type rep_unitcell
  public :: rep_unitcell

  !> Wigner-Seitz cell options (reptype_wscell; accessed as r%ws%...)
  type rep_wscell
     integer :: lattice = replat_primitive ! lattice whose WS cell is drawn (replat_*)
     real*8 :: origin(3) = 0d0 ! origin shift applied to all cells (fractional)
     logical :: showfaces = .true. ! draw the faces
     real(c_float) :: rgb(3) = wsface_rgb_def ! face color
     real*8 :: alpha = wsalpha_def ! face opacity (1 = opaque)
     logical :: showedges = .true. ! draw the edges
     real*8 :: edge_rad = wsedgerad_def ! edge cylinder radius (bohr)
     real(c_float) :: edge_rgb(3) = wsedge_rgb_def ! edge color
     real*8, allocatable :: pts(:,:) ! lattice points with a cell drawn (fractional; reciprocal: hkl)
     integer :: nrange = 1 ! Brillouin zone: the reciprocal lattice points listed have |h|,|k|,|l| <= nrange
     ! face/vertex counts shown in the editor, and the lattice and
     ! system geometry revision they were calculated for (not saved)
     integer :: nf = 0, nv = 0
     integer :: cache_lattice = -1, cache_rev = -1
  end type rep_wscell
  public :: rep_wscell

  !> Lattice vectors options (reptype_latvec; accessed as r%lv%...)
  type rep_latvec
     integer :: lattice = replat_primitive ! lattice whose points are drawn (replat_*)
     real*8 :: rad = latvec_rad_def ! sphere radius (bohr)
     real(c_float) :: rgb(3) = latvec_rgb_def ! sphere color
     real*8 :: alpha = 1d0 ! sphere opacity (1 = opaque)
     logical :: usecenrgb = .false. ! the points at a centering vector other than the origin have their own color
     real(c_float) :: cenrgb(3) = latvec_cenrgb_def ! color of the centering points
     real*8 :: border_size = atomborder_def ! sphere border size (bohr)
     real(c_float) :: border_rgb(3) = 0._c_float ! sphere border color
     integer :: margin = 0 ! cells added on each side of the region drawn (transients only; not saved)
     integer :: nrange = 1 ! reciprocal lattice: the points drawn have |h|,|k|,|l| <= nrange
     real*8, allocatable :: hide(:,:) ! points not drawn (fractional; reciprocal: hkl)
  end type rep_latvec
  public :: rep_latvec

  !> Surface options (reptype_surface; accessed as r%surf%...). The
  !> object draws the surface of a region of the results of the
  !> atomic properties of its system (atprop_results, in systems) as a
  !> mesh of triangles, for the regions that have one: the basins of a
  !> bisection. It has no geometry of its own: the mesh is made from
  !> the results whenever the object is drawn (atprop_region_mesh),
  !> and the object knows its region by the position of the region
  !> (atprop_region_at), so it draws nothing if the results no longer
  !> have it. In a crystal it is drawn at the copies of that position
  !> in the cells that the view draws. Its color is one for the whole
  !> surface or, at each vertex, that of the value of a field or an
  !> expression there (atprop_region_values, which keeps the values),
  !> through a colormap.
  !> A sigma-hole surface (flavor repflavor_sigsurface) is the same
  !> for the sigma-holes of an atom of its system (sighole_entry, in
  !> systems): the surface that was examined for them (their mesh),
  !> and a marker at each of the sigma-holes. It has no region (set
  !> is false): it knows its atom by its number, and draws nothing if
  !> the system has no sigma-holes of the atom for its geometry. Its
  !> color is one, or that of the electrostatic potential at each
  !> vertex, which the results have (imap_mode = iso_map_field, with
  !> no field of its own), in a range symmetric about zero unless one
  !> is given.
  type rep_surface
     logical :: set = .false. ! the object has a region
     real*8 :: x(3) = 0d0 ! position of the region (cryst. coords., as the results give it)
     integer :: iat = 0 ! sigma-hole surface: the atom with the sigma-holes (cell atom; 0 = none)
     logical :: markers = .true. ! sigma-hole surface: draw the markers of the sigma-holes
     real(c_float) :: rgb(3) = surf_rgb_def ! color (imap_mode = iso_map_color)
     real*8 :: alpha = surf_alpha_def ! opacity (1 = opaque)
     ! coloring by the values of a field or an expression (imap_mode = iso_map_field, iso_map_expr)
     integer :: imap_mode = iso_map_color ! where the color comes from: iso_map_color, iso_map_field or iso_map_expr
     type(field_ref) :: mapref ! field whose values color the surface (id = -1: none chosen yet)
     character(len=iso_explen) :: mapexpr = "" ! expression whose values color the surface
     integer :: icmap = iso_cmap_seq ! colormap (index into iw_cmap_name)
     logical :: icmap_auto = .true. ! colormap follows the values (sequential/diverging) until the user picks one
     real*8 :: maprange(2) = (/0d0,1d0/) ! values at the two ends of the colormap
     logical :: maprange_auto = .true. ! range follows the values on the surface until the user sets it
     ! what the object was last drawn with (not saved)
     logical :: mapped = .false. ! the colors were those of the field or the expression
     logical :: mapoutdomain = .false. ! some vertices had no value (outside the domain of the field, or the
                                       ! expression could not be evaluated there)
     character(len=iso_explen) :: maperr = "" ! why the expression could not be used (empty = it could)
  end type rep_surface
  public :: rep_surface

  !> Guest system options (reptype_guest; accessed as r%guest%...). The
  !> object draws the atoms and the bonds of another system (the guest)
  !> in the view of the system that owns the object (the host). The
  !> system of the object (r%id) is the guest, so its atom, bond and
  !> molecule options and styles (r%atoms, r%bonds, r%mols) are those
  !> of the guest, and so is the Display here. The guest is placed at
  !> x' = rot x + trans, where x and x' are Cartesian coordinates (bohr)
  !> as the structures of the guest and of the host give them (in a
  !> molecule, from the origin of the molecule, not of its cell). Its
  !> atoms and bonds cannot be picked.
  type rep_guest
     integer*8 :: sysuid = 0 ! unique identifier of the guest system, the one in slot r%id (0 = none)
     real*8 :: rot(3,3) = eye ! rotation that places the guest in the host
     real*8 :: trans(3) = 0d0 ! translation that places the guest in the host (bohr)
     logical :: atoms = .true. ! draw the atoms
     logical :: bonds = .true. ! draw the bonds
     logical :: hideh = .false. ! do not draw the hydrogens
     real(c_float) :: rgb(3) = guest_rgb_def ! color mixed with the colors of the atoms and bonds
     real(c_float) :: mix = 0._c_float ! how much of it (0 = their own colors, 1 = this color only)
     real(c_float) :: alpha = 1._c_float ! opacity of the atoms (1 = opaque; the bonds are opaque)
     real*8 :: radscale = 1d0 ! scale of the atomic radii
     real*8 :: bondscale = 1d0 ! scale of the bond radii
     ! two crystals whose lattices the placement takes onto each other:
     ! the atoms of the guest are those that go with the atoms of the
     ! host that are shown (not allocated: the guest in its own cells)
     integer, allocatable :: pairs(:,:) ! (4,atom of the cell of the host): atom of the cell of the guest and lattice vector of its image (0 = none)
     real*8 :: pairtol = 0d0 ! another image of the host atom: its guest atom is the one nearest to where the pair moves, if closer than this (bohr)
     integer :: revh = -1 ! geometry revision of the host when the pairs were made (sysconf%rev_geometry; -1 = not known)
     integer :: revg = -1 ! geometry revision of the guest when the pairs were made (-1 = not known)
     character(len=:), allocatable :: placed ! how the placement was made, for the editor (not allocated: the guest in its own coordinates)
     logical :: drawn = .false. ! the guest is in the draw lists of the last build (they need a rebuild when it goes)
     type(scene_display) :: disp ! the Display of the guest: the part of it that is drawn
  end type rep_guest
  public :: rep_guest

  !> Special k-points options (reptype_skpoints; accessed as r%skp%...).
  !> The points come from the system (sysc%skp, calculated once per
  !> geometry); sizes are in bohr^-1.
  type rep_skpoints
     logical :: equiv = .false. ! draw the symmetry-equivalent images of the points too
     real*8 :: rad = skp_rad_def ! sphere radius (bohr^-1)
     real(c_float) :: rgb(3) = skp_rgb_def ! sphere color
     real*8 :: alpha = 1d0 ! sphere opacity (1 = opaque)
     real*8 :: border_size = atomborder_def ! sphere border size (bohr^-1)
     real(c_float) :: border_rgb(3) = 0._c_float ! sphere border color
     logical :: showlabels = .true. ! draw the labels
     real*8 :: label_scale = label_scale_def ! label size, relative to the sphere radius
     real(c_float) :: label_rgb(3) = 0._c_float ! label color
     logical :: label_const_size = .false. ! labels have a constant size (do not scale with zoom)
     real*8 :: label_offset(3) = 0d0 ! offset of the labels (Å)
     character(len=8), allocatable :: hide(:) ! points not drawn (HPKOT labels)
  end type rep_skpoints
  public :: rep_skpoints

  !> A point of a k-path (rep_kpath)
  type kpath_point
     character(len=16) :: lbl = "" ! label (HPKOT notation, or the user's)
     real*8 :: x(3) = 0d0 ! reciprocal crystallographic coordinates (no 2*pi)
     logical :: break = .false. ! the path jumps to this point: no segment from the previous one
  end type kpath_point
  public :: kpath_point

  !> K-path options (reptype_kpath; accessed as r%kpath%...). The
  !> path is an ordered list of points, joined by segments (drawn as
  !> arrows, to show the direction) except where it breaks; a new
  !> object takes the band path suggested for the system
  !> (kpath_seed). Sizes are in bohr^-1.
  type rep_kpath
     integer :: npt = 0 ! number of points
     type(kpath_point), allocatable :: pt(:) ! the points, in order
     integer :: isel = 0 ! point selected in the editor, drawn highlighted (0 = none; not saved)
     integer :: ihover = 0 ! point under the mouse in the editor table, drawn highlighted (0 = none; not saved)
     real*8 :: rad = kpath_rad_def ! arrow shaft radius
     real(c_float) :: rgb(3) = kpath_rgb_def ! arrow and point color
     logical :: showpts = .true. ! draw a sphere at each point
     real*8 :: ptrad = kpath_ptrad_def ! point sphere radius
     logical :: showlabels = .false. ! draw the point labels
     real*8 :: label_scale = label_scale_def ! label size, relative to the point sphere radius
     real(c_float) :: label_rgb(3) = 0._c_float ! label color
     logical :: label_const_size = .false. ! labels have a constant size
     real*8 :: label_offset(3) = 0d0 ! offset of the labels (Å)
     integer :: fmt = 0 ! export format (kpath_fmt_*)
     integer :: nseg = 20 ! export: k-points per segment
  end type rep_kpath
  public :: rep_kpath

  ! k-path export formats
  integer, parameter, public :: kpath_fmt_text = 0 ! text table of labels and coordinates
  integer, parameter, public :: kpath_fmt_qe = 1 ! Quantum ESPRESSO K_POINTS crystal_b card
  integer, parameter, public :: kpath_fmt_vasp = 2 ! VASP KPOINTS in line mode
  integer, parameter, public :: kpath_fmt_NUM = 2

  !> Cartesian/crystallographic axes options (reptype_axes; accessed as r%axes%...)
  type rep_axes
     integer(c_int) :: kind ! 0 = cartesian, 1 = crystallographic
     integer(c_int) :: placement ! axplace_scene (at the origin) or axplace_window (at a window position)
     integer(c_int) :: coordtype ! origin coordinates: 0 = crystallographic, 1 = cartesian (angstrom), 2 = cartesian (bohr)
     real*8 :: origin(3) = 0d0 ! origin of the axes (coordinates per coordtype)
     real*8 :: winpos(2) ! window position (fractions from left and bottom) when window-anchored
     real*8 :: length ! length of each axis
     real*8 :: radius ! radius of the axis shafts
     real*8 :: conelength ! length of the arrowhead cones
     real*8 :: coneradius ! base radius of the arrowhead cones
     real(c_float) :: rgb(3,3) ! color of the x, y, z axes
     logical :: showlabels ! draw x/y/z labels at the axis tips
     real*8 :: labelscale ! scale for the axis labels
     logical :: labelconstsize ! whether the labels have constant size or scale with the arrowhead
     real(c_float) :: labelrgb(3) ! color of the axis labels
     character(kind=c_char,len=32) :: labelstr(3) ! text of the x, y, z axis labels
     real*8 :: labeldistance ! distance along the axis from the arrowhead to the label (all axes)
     real*8 :: labeloffset(3,3) ! per-axis (cartesian) offset of the label from that position
     real*8 :: scale ! global scale factor applied to the whole gizmo (arrows and labels)
     logical :: scale_auto ! auto-size the window-anchored gizmo from the scene radius
     logical :: scalewithzoom ! whether the window-anchored gizmo scales when the scene is zoomed
   contains
     procedure :: origin_cart => rep_axes_origin_cart
     procedure :: set_origin_cart => rep_axes_set_origin_cart
     procedure :: dirs => rep_axes_dirs
  end type rep_axes
  public :: rep_axes

  ! shape kinds for the shapes representation
  integer, parameter, public :: shapekind_sphere = 1
  integer, parameter, public :: shapekind_box = 2
  integer, parameter, public :: shapekind_arrow = 3
  integer, parameter, public :: shapekind_cone = 4
  integer, parameter, public :: shapekind_cylinder = 5
  integer, parameter, public :: shapekind_NUM = 5
  character(len=8), parameter, public :: shapekind_name(shapekind_NUM) = (/&
     "Sphere  ",&
     "Box     ",&
     "Arrow   ",&
     "Cone    ",&
     "Cylinder"/)
  character(len=*,kind=c_char), parameter, public :: shapekind_combostr = &
     "Sphere" // c_null_char // "Box" // c_null_char // "Arrow" // c_null_char //&
     "Cone" // c_null_char // "Cylinder" // c_null_char

  !> A geometric shape (sphere, box,...)
  type rep_shape
     integer :: kind = shapekind_sphere ! shape kind (shapekind_*)
     logical :: shown = .true. ! whether this shape is drawn
     real*8 :: x1(3) = 0d0 ! center/anchor (cartesian, bohr; molecules: absolute frame)
     real*8 :: v(3,3) = 0d0 ! the shape's vector(s) from x1 (cartesian, bohr)
     real*8 :: rad = 1d0 ! radius/thickness (bohr)
     real*8 :: headr = arrow_headr_def ! arrow: arrowhead radius, in shaft radii
     real*8 :: headl = arrow_headl_def ! arrow: arrowhead length, as a fraction of the arrow
     real(c_float) :: rgb(3) = 0._c_float ! color
     real(c_float) :: alpha = 1._c_float ! opacity (1 = opaque)
     logical :: rim = .false. ! sphere: outlined, and if translucent drawn as a volume (the opacity
                              ! growing toward the rim); set for the shapes the user creates and
                              ! for the transient ones that mark points
  end type rep_shape
  public :: rep_shape

  !> Shapes representation options (reptype_shapes; accessed as r%shapes%...)
  type rep_shapes
     integer :: nshape = 0 ! number of shapes in the list
     type(rep_shape), allocatable :: shape(:) ! the shapes
     integer :: isel = 0 ! shape being edited in the object editor
  end type rep_shapes
  public :: rep_shapes

  ! shape kinds for the planar shapes representation
  integer, parameter, public :: planarkind_ellipse = 1
  integer, parameter, public :: planarkind_rect = 2
  integer, parameter, public :: planarkind_polygon = 3
  integer, parameter, public :: planarkind_polyline = 4
  integer, parameter, public :: planarkind_arrow = 5 ! a straight arrow, or a line without heads
  integer, parameter, public :: planarkind_curve = 6 ! a curved arrow or line (quadratic Bezier)
  integer, parameter, public :: planarkind_freehand = 7
  integer, parameter, public :: planarkind_NUM = 7
  character(len=9), parameter, public :: planarkind_name(planarkind_NUM) = (/&
     "Ellipse  ",&
     "Rectangle",&
     "Polygon  ",&
     "Polyline ",&
     "Arrow    ",&
     "Curve    ",&
     "Freehand "/)

  ! arrowheads of a planar arrow or curve (none = a line)
  integer, parameter, public :: planarheads_none = 0 ! no heads: a line
  integer, parameter, public :: planarheads_end = 1 ! at the last point
  integer, parameter, public :: planarheads_start = 2 ! at the first point
  integer, parameter, public :: planarheads_both = 3 ! at both ends
  character(len=*,kind=c_char), parameter, public :: planarheads_combostr = &
     "None" // c_null_char // "End" // c_null_char // "Start" // c_null_char // "Both" // c_null_char

  ! fills of a closed planar shape
  integer, parameter, public :: planarfill_none = 0
  integer, parameter, public :: planarfill_solid = 1
  integer, parameter, public :: planarfill_hatched = 2
  integer, parameter, public :: planarfill_crosshatched = 3
  character(len=*,kind=c_char), parameter, public :: planarfill_combostr = &
     "None" // c_null_char // "Solid" // c_null_char // "Hatched" // c_null_char //&
     "Cross-hatched" // c_null_char

  ! outline styles of a planar shape
  integer, parameter, public :: planardash_solid = 0
  integer, parameter, public :: planardash_dashed = 1
  integer, parameter, public :: planardash_dotted = 2
  character(len=*,kind=c_char), parameter, public :: planardash_combostr = &
     "Solid" // c_null_char // "Dashed" // c_null_char // "Dotted" // c_null_char

  ! default bend of a new curve: offset of its middle point from the
  ! chord, as a fraction of the chord length (to the left of it)
  real*8, parameter, public :: planar_curve_bend_def = 0.25d0

  !> A planar shape, drawn directly on the screen. All positions and
  !> lengths are in the NDC of the render buffer (the square render
  !> texture spans -1 to 1 in x and y; the view shows a centered crop of
  !> it), so the shapes keep their shape and their place over the scene
  !> when the window is resized or the image exported.
  type planar_shape
     integer :: kind = planarkind_ellipse ! shape kind (planarkind_*)
     logical :: shown = .true. ! whether this shape is drawn
     real*8 :: xc(2) = 0d0 ! ellipse/rectangle: center
     real*8 :: hs(2) = planar_size_def ! ellipse/rectangle: half-sizes along the (rotated) axes
     real*8 :: ang = 0d0 ! ellipse/rectangle: rotation angle (radians, counterclockwise)
     integer :: npt = 0 ! polygon/polyline/arrow/curve/freehand: number of points
     real*8, allocatable :: x(:,:) ! polygon/polyline/arrow/curve/freehand: the points (2,npt); a curve
                                   ! has three, its start, the point midway along it, and its end
     logical :: stroke = .true. ! draw the outline
     real*8 :: width = planar_width_def ! outline width
     integer :: dash = planardash_solid ! outline style (planardash_*)
     real(c_float) :: rgb(3) = planar_rgb_def ! outline color
     real(c_float) :: alpha = 1._c_float ! outline opacity
     real(c_float) :: fillrgb(3) = planar_fillrgb_def ! fill color
     real(c_float) :: fillalpha = planar_fillalpha_def ! fill opacity
     integer :: filltype = planarfill_none ! fill of the inside (planarfill_*; closed kinds only)
     real*8 :: hatchang = planar_hatchang_def ! hatched fill: angle of the lines (radians, counterclockwise)
     real*8 :: hatchsp = planar_hatchsp_def ! hatched fill: distance between the lines
     real*8 :: hatchw = planar_hatchw_def ! hatched fill: width of the lines
     integer :: heads = planarheads_end ! arrow/curve: ends that carry an arrowhead (planarheads_*)
     real*8 :: headl = planar_headl_def ! arrow/curve: arrowhead length, in outline widths
     real*8 :: headw = planar_headw_def ! arrow/curve: arrowhead width, in outline widths
     logical :: infront = .true. ! drawn on top of the scene (else only over the background)
  end type planar_shape
  public :: planar_shape

  !> Planar shapes representation options (reptype_planar; accessed as r%planar%...)
  type rep_planar
     integer :: nshape = 0 ! number of shapes in the list (later shapes are drawn on top)
     type(planar_shape), allocatable :: shape(:) ! the shapes
     integer :: isel = 0 ! selected shape: edited in the object editor, handles in the view
  end type rep_planar
  public :: rep_planar

  !> Legend options (reptype_legend; accessed as r%legend%...). A box in
  !> a corner of the view with one row per atomic species: a sphere in
  !> the atom color and the element symbol.
  type rep_legend
     integer :: corner = legcorner_topright ! corner of the view (legcorner_*)
     real*8 :: scale = 1d0 ! size (1 = a line of text is legend_textheight high)
     real(c_float) :: textrgb(3) = legend_textrgb_def ! text color
     real(c_float) :: bgrgb(3) = legend_bgrgb_def ! box background color
     real(c_float) :: bgalpha = legend_bgalpha_def ! box background opacity
     logical :: border = .true. ! draw the border of the box
     real(c_float) :: borderrgb(3) = legend_borderrgb_def ! box border color
     ! per-species rows (geometry-dependent; rebuilt when the species change)
     integer :: nspc = 0 ! number of species the rows are for
     integer, allocatable :: spcz(:) ! atomic numbers of the species the rows are for (nspc)
     character(len=10), allocatable :: spcname(:) ! names of the species the rows are for (nspc)
     logical, allocatable :: shown(:) ! whether each species has a row (nspc)
     character(len=legend_label_len), allocatable :: label(:) ! text of each species row (nspc)
  end type rep_legend
  public :: rep_legend

  !> Scale bar options (reptype_scalebar; accessed as r%scalebar%...). A
  !> horizontal segment in a corner of the view, with its length on
  !> top, that is value long in the scene at the current zoom.
  type rep_scalebar
     real*8 :: value = 1d0 ! length of the bar, in units of unit
     integer :: unit = scaleunit_angstrom ! unit of the length (scaleunit_*)
     integer :: heads = planarheads_none ! arrowheads (planarheads_none or planarheads_both)
     integer :: corner = legcorner_bottomleft ! corner of the view (legcorner_*), or scalepos_custom
     real*8 :: winpos(2) = scalebar_winpos_def ! scalepos_custom: center of the bar (fractions from left/bottom)
     logical :: showtext = .true. ! draw the text over the bar
     logical :: customtext = .false. ! the text is text (else the length and its unit)
     character(len=scalebar_text_len) :: text = "" ! custom text
     real*8 :: scale = 1d0 ! text size (1 = legend_textheight high)
     real*8 :: width = scalebar_width_def ! line width
     real(c_float) :: rgb(3) = scalebar_rgb_def ! line color
     real(c_float) :: textrgb(3) = scalebar_textrgb_def ! text color
  end type rep_scalebar
  public :: rep_scalebar

  !> Color bar options (reptype_colorbar; accessed as r%colorbar%...).
  !> A strip with the colormap of an isosurface or a basin surface
  !> colored by the values of a field or an expression, or of the
  !> atoms of an atoms object colored by an atomic property, with tick
  !> values along it and a title, in a corner of the view.
  type rep_colorbar
     integer*8 :: srcuid = 0 ! object whose colors are shown, by its uid: an isosurface object, an atoms
                             ! object colored by an atomic property, or a colored basin surface (0 = the
                             ! first shown isosurface object with a colored isosurface, else the first
                             ! such atoms object, else the first such basin surface)
     integer*8 :: slotuid = 0 ! isosurface of an isosurface object, by its uid (0 = its first shown colored isosurface)
     integer :: corner = legcorner_bottomright ! corner of the view (legcorner_*), or scalepos_custom
     real*8 :: winpos(2) = colorbar_winpos_def ! scalepos_custom: center of the strip (fractions from left/bottom)
     logical :: vertical = .true. ! vertical (low values at the bottom) or horizontal (low on the left)
     real*8 :: length = colorbar_length_def ! length of the strip (fraction of the height or width of the view)
     real*8 :: thick = colorbar_thick_def ! thickness of the strip
     integer :: nticks = colorbar_nticks_def ! number of tick values, evenly spaced, with the two ends
     real*8 :: scale = 1d0 ! text size (1 = legend_textheight high)
     real(c_float) :: textrgb(3) = colorbar_textrgb_def ! text color
     logical :: border = .true. ! draw the border of the strip and the tick marks
     real(c_float) :: borderrgb(3) = colorbar_borderrgb_def ! border and tick color
     logical :: showtitle = .true. ! draw the title
     logical :: customtitle = .false. ! the title is title (else the field or the expression)
     character(len=colorbar_text_len) :: title = "" ! custom title
     real*8 :: titleoff(2) = 0d0 ! displacement of the title from its place, centered over the strip
                                 ! (right and up, in text heights)
  end type rep_colorbar
  public :: rep_colorbar

  ! The quantity of a field in the line, plane map, and grid forms
  ! (nti): 0 to nquant-1 = a property of the field (as in LINE, PLANE
  ! and CUBE; short names for labels, $1:lap); nquant + j = chemical
  ! function arith_names(j) of the field, evaluated as an expression
  ! (elf(1)).
  integer, parameter, public :: nquant = 12
  character(len=8), parameter :: quant_short(0:nquant-1) = (/&
     "        ",":gx     ",":gy     ",":gz     ",":g      ",":hxx    ",&
     ":hxy    ",":hxz    ",":hyy    ",":hyz    ",":hzz    ",":lap    "/)
  public :: quant_chem, quant_eval, quant_label, quant_key, quant_ready

  !> A map of a field on a region of a plane, as PLANE calculates it:
  !> the plane, the region, the number of points, the quantity, and how
  !> it is colored and contoured (the plane map objects, reptype_slice,
  !> and their editor). The points are fractional for
  !> crystals and Cartesian Å for molecules (as the coordinates of the
  !> forms of the GUI): the origin, the end of the first side, and a
  !> point on the second side.
  type plane_def
     real*8 :: xp(3,3) = 0d0 ! the three points
     integer :: region = 0 ! 0 = rectangle, 1 = parallelogram (as PLANE)
     real*8 :: margin = 0d0 ! extra length added on every side (Å)
     real*8 :: step = 0.1d0 ! displacement of the Move buttons (Å; not saved)
     logical :: update = .true. ! the map is calculated again on every change (off: not until it is on again; not saved)
     integer(c_int) :: nx = 101 ! number of points along the first side
     integer(c_int) :: ny = 101 ! number of points along the second side
     logical :: autonpts = .true. ! nx and ny follow from the size of the region (autopoints)
     ! the cost of the quantity, for autopoints (probed; not saved)
     real*8 :: tpoint = 0d0 ! wall time per point (s; 0 = unknown)
     integer*8, allocatable :: tpointkey(:) ! the quantity it was measured for
     character(len=:), allocatable :: tpointexpr ! ... and its expression
     ! the quantity: a field and its PLANE property, or an expression
     logical :: isexpr = .false.
     type(field_ref) :: fref
     integer :: nti = 0
     character(len=1024) :: expr = ""
     character(len=1024) :: exprerr = "" ! what is wrong with it (checked as it is typed)
     ! the colors: colormap (iw_cmap_*), scale (0 = linear, 1 = log|f|,
     ! 2 = atan), and a fixed range
     integer :: icmap = 1
     integer :: cscale = 1
     logical :: crange = .false.
     real*8 :: cmin = 0d0, cmax = 1d0
     ! the contour lines: shown, kind (niso_* of tools_math), number,
     ! range, list, and colors
     logical :: showcont = .true.
     integer :: ctype = 2 ! niso_log
     integer(c_int) :: nlev = 21
     logical :: lrange = .false.
     real*8 :: lmin = 0d0, lmax = 1d0
     character(len=1024) :: llist = ""
     real(c_float) :: rgbpos(3) = (/0.05_c_float,0.05_c_float,0.05_c_float/) ! positive levels
     real(c_float) :: rgbneg(3) = (/0.85_c_float,0.10_c_float,0.10_c_float/) ! zero and negative
   contains
     procedure :: set_defaults => plane_def_set_defaults ! the plane for a new system
     procedure :: corners => plane_def_corners ! the corners of the region and the frame of the plane
     procedure :: grid => plane_def_grid ! the grid of the region
     procedure :: autopoints => plane_def_autopoints ! nx and ny from the size of the region
     procedure :: key => plane_def_key ! what the values depend on
     procedure :: values => plane_def_values ! the values on the grid
     procedure :: levels => plane_def_levels ! the contour levels
     procedure :: contours => plane_def_contours ! the contour lines
     procedure :: contkey => plane_def_contkey ! what the contour lines depend on (with llist)
     procedure :: cvalue => plane_def_cvalue ! a value on the scale of the colors
     procedure :: colors => plane_def_colors ! the colors of the values
     procedure :: colorkey => plane_def_colorkey ! what the colors depend on
  end type plane_def
  public :: plane_def

  ! the limits of the number of points along each side of a plane map,
  ! and of the number of contour levels
  integer(c_int), parameter, public :: plane_npts_min = 2
  integer(c_int), parameter, public :: plane_npts_max = 500 ! the values are calculated in the frame
  integer(c_int), parameter, public :: plane_nlev_max = 1000
  ! the automatic number of points: the spacing aimed at (Å), the
  ! smallest number of points along the longer side, and the largest
  ! number of points in all
  real*8, parameter, public :: plane_auto_spacing = 0.05d0
  integer, parameter, public :: plane_auto_nmin = 101
  integer, parameter, public :: plane_auto_ntot = 250000
  real*8, parameter, public :: plane_auto_tmax = 3d0 ! longest time of a map (s), for slow quantities

  !> The values and the contour lines of a plane map object, cached
  !> (calculated again when their keys change; moved, not copied, by
  !> the undo snapshots).
  type slice_cache
     real*8, allocatable :: ff(:,:) ! the values on the grid
     real*8 :: x0(3) = 0d0, uu(3) = 0d0, vv(3) = 0d0 ! the grid (cell-frame Cartesian bohr)
     real*8 :: e1(3) = 0d0, e2(3) = 0d0 ! orthonormal frame of the plane
     real*8 :: a0(3) = 0d0 ! origin of the plot of the map (the first point when the grid was calculated)
     character(len=:), allocatable :: errmsg ! why there are no values
     integer*8, allocatable :: key(:)
     character(len=:), allocatable :: keyexpr
     integer*8 :: gen = 0 ! uid of the last calculation of the values (new_uid; 0 = never)
     integer*8 :: gencolor = 0, gencont = 0 ! same, of the colors and of the contour lines
     real*8 :: cmin = 0d0, cmax = 1d0 ! the range of the colors of the map
     ! the contour lines, in the frame of the region (as rhoplot_contour_lines)
     integer :: nline = 0
     integer, allocatable :: lptr(:), liso(:)
     real*8, allocatable :: xy(:,:), ziso(:)
     integer*8, allocatable :: keycont(:)
     character(len=:), allocatable :: keylist
     ! the colored mesh of the values, and what its colors are made from
     type(dl_mesh) :: mesh
     integer*8, allocatable :: keycolor(:)
     ! the shape of the mesh: whether it is a relief, and what it is
     ! made from
     logical :: isrelief = .false.
     integer*8, allocatable :: keyshape(:)
  end type slice_cache
  public :: slice_cache
  public :: slice_update_cache

  ! default radius of the contour lines of a plane map object (bohr)
  real*8, parameter, public :: slice_crad_def = 0.02d0 / bohrtoa
  ! default height of the relief of a plane map object (bohr)
  real*8, parameter, public :: slice_rheight_def = 2d0 / bohrtoa

  !> The relief of a plane map: the map rises over the plane, along
  !> its normal, with the value on its own scale (0 = linear, 1 =
  !> log|f|, 2 = atan), from zero at the bottom of the range (fixed, or
  !> the range of the values on the map) to the height at the top
  !> (clipped to it).
  type relief_def
     logical :: on = .false.
     real*8 :: height = slice_rheight_def ! bohr
     logical :: flip = .false. ! the relief goes against the normal of the plane
     integer :: scale = 0
     logical :: frange = .true.
     real*8 :: fmin = 0d0, fmax = 1d0
  end type relief_def
  public :: relief_def

  !> Plane map options (reptype_slice; accessed as r%slice%...): a map
  !> of a field on a region of a plane drawn in the scene, as a colored
  !> mesh with contour lines.
  type rep_slice
     type(plane_def) :: d ! the map
     real(c_float) :: alpha = 1._c_float ! opacity
     real*8 :: crad = slice_crad_def ! radius of the contour lines (bohr)
     type(relief_def) :: rl ! the relief
     type(slice_cache), allocatable :: c ! the values and the lines
  end type rep_slice
  public :: rep_slice

  !> Symmetry element options (reptype_symelem; accessed as r%symelem%...).
  type rep_symelem
     type(symelem_style) :: style ! element-type snapshot + per-type visibility (geometry-dependent)
     real*8 :: origin(3) = 0d0 ! molecules: origin the elements pass through (coords per coordtype)
     integer(c_int) :: coordtype = 0 ! origin coords: 0=crystallographic, 1=cartesian (angstrom), 2=cartesian (bohr)
     logical :: usecustomrgb = .false. ! true: use rgb for all; false: per-order/default colors
     real(c_float) :: rgb(3) = symelem_rgb_def ! color of the symmetry elements (usecustomrgb)
     real*8 :: size = 0d0 ! system bounding-sphere radius for sizing (bohr; stamped in build_lists)
     real*8 :: cen(3) = 0d0 ! system center for sizing (bohr; stamped in build_lists)
  end type rep_symelem
  public :: rep_symelem

  !> Per-molecule display options (all atom-based kinds; accessed as r%mols%...)
  type rep_mols
     type(mol_geom_style) :: style ! molecule styles (geometry-dependent)
  end type rep_mols
  public :: rep_mols

  !> Coordination polyhedra options (reptype_polyhedra; accessed as r%poly%...)
  type rep_poly
     type(coordpoly_geom_style) :: style ! center/corner/distance geometry (geometry-dependent)
     real*8 :: alpha = polyalpha_def ! face opacity (1 = opaque)
     logical :: usecentercolor = poly_usecentercolor_def ! faces take the central atom color
     real(c_float) :: rgb(3) = polyface_rgb_def ! face color when not using the central atom color
     real*8 :: edge_rad = polyedgerad_def ! edge cylinder radius (bohr)
     real(c_float) :: edge_rgb(3) = polyedge_rgb_def ! edge cylinder color
     logical :: usecentercolor_edge = poly_usecentercolor_edge_def ! edges take the central atom color
     real*8 :: coplanar_eps = polycoplanar_def ! coplanarity tolerance for the planar-polygon path (bohr)
     logical :: showcorners = poly_showcorners_def ! also draw the corner atoms, even if outside the selection
     integer :: ihighlight = 0 ! non-equivalent atom whose polyhedra are drawn in rgbhl (0 = none)
     real(c_float) :: rgbhl(3) = iso_rgb_hl ! face color of the highlighted polyhedra
  end type rep_poly
  public :: rep_poly

  !> User text annotation (reptype_text)
  type text_item
     logical :: shown = .true. ! whether this text is drawn
     character(kind=c_char,len=:), allocatable :: str ! the text (newlines allowed)
     integer(c_int) :: placement = textpos_screen ! placement mode (textpos_*)
     real*8 :: winpos(2) = text_winpos_def ! viewport position, fractions from left/bottom (textpos_screen)
     real*8 :: pos(3) = 0d0 ! 3D anchor: fractional (crystal) or angstrom (molecule) (textpos_point)
     integer(c_int) :: idx1(4) = 0 ! atom anchor/bond atom 1: cell atom + lattice vector; 0 = unset
     integer(c_int) :: idx2(4) = 0 ! bond atom 2: cell atom + lattice vector; 0 = unset
     real*8 :: scale = text_scale_def ! text size
     real(c_float) :: rgb(3) = 0._c_float ! text color
     logical :: scalewithzoom = .false. ! text scales with zoom (vs constant on-screen size)
     real*8 :: offset(2) = 0d0 ! in-plane on-screen offset (angstrom; 3D placements only)
     logical :: depth = .true. ! 3D placements: text is occluded by objects in front of it
     logical :: infront = .true. ! on-screen placement: text in front of (vs behind) the scene
  end type text_item
  public :: text_item

  !> Text annotation options (reptype_text; accessed as r%text%...)
  type rep_text
     integer :: ntext = 0 ! number of text items
     integer :: isel = 0 ! the selected item (0 = none)
     type(text_item), allocatable :: t(:) ! the text items
  end type rep_text
  public :: rep_text

  !> A measurement (reptype_measure). The number of atoms sets the
  !> kind: 2 = distance (Å), 3 = angle (deg, vertex = atom 2), 4 =
  !> dihedral (deg, axis = atoms 2-3).
  !> A measurement (reptype_measure). Style is per-item: each measurement
  !> carries its own color, radii, opacities, label size, and decimals.
  type measurement_item
     logical :: shown = .true. ! whether this measurement is drawn
     integer :: n = 0 ! number of atoms (2=distance, 3=angle, 4=dihedral)
     integer(c_int) :: idx(4,4) = 0 ! per-atom anchor (1:4,iatom): cell atom id (or CP idx(1) < 0) + lattice vector
     integer*8 :: stamp(4) = 0 ! identity stamp of each anchor when it was set
     real(c_float) :: rgb(3) = measure_rgb_dist_def ! color
     real*8 :: rad = measure_rad_def ! radius of the segment/arms/edges (bohr)
     real*8 :: sectorrad = measure_sectorrad_def ! radius of the angle/dihedral sector (bohr)
     real*8 :: sectoralpha = measure_sectoralpha_def ! opacity of the angle/dihedral sector
     real*8 :: planealpha = measure_planealpha_def ! opacity of the dihedral planes
     real*8 :: planeext = measure_planeext_def ! fractional extension of the dihedral planes beyond the atoms
     real*8 :: textscale = measure_textscale_def ! size of the numeric label
     integer :: ndec = measure_ndeclen_def ! decimal places for this item's value
     logical :: dashed = .false. ! draw the segment as a dashed (vs solid) line
     real*8 :: dashlen = measure_dashlen_def ! dash period for a dashed segment (bohr)
     logical :: orient = .true. ! orient the label along the segment (vs always horizontal)
     logical :: scalesystem = .true. ! label scales with the system size (vs constant on-screen size)
     real*8 :: offset(2) = 0d0 ! in-plane (screen-relative) offset of the label, angstrom
   contains
     procedure :: set_defaults => measurement_item_set_defaults
     procedure :: copy_style => measurement_item_copy_style
     procedure :: set_anchor => measurement_item_set_anchor
     procedure :: anchors_xfrac => measurement_item_anchors_xfrac
     procedure :: matches => measurement_item_matches
  end type measurement_item
  public :: measurement_item

  !> Measurement options (reptype_measure)
  type rep_measure
     integer :: nitem = 0 ! number of measurement items
     type(measurement_item), allocatable :: item(:) ! the measurement items
     integer :: isel = 0 ! selected item (for the per-item editor under the table)
  end type rep_measure
  public :: rep_measure

  !> One isosurface of the isosurface object: the level, how it is drawn,
  !> and the triangulation cached for it. The build stamp is on the
  !> isosurface itself, so isosurfaces can be added, removed, and
  !> re-leveled without disturbing the meshes of the others.
  type iso_slot
     integer*8 :: uid = 0 ! unique identifier of this isosurface (global new_uid)
     real*8 :: isoval = 0d0 ! isovalue
     logical :: shown = .true. ! whether this isosurface is drawn in the scene
     real(c_float) :: rgb(3) = iso_rgb_def ! color (imap_mode = iso_map_color)
     real(c_float) :: alpha = iso_alpha_def ! opacity (1 = opaque)
     ! coloring by the values of another field (imap_mode = iso_map_field)
     integer :: imap_mode = iso_map_color ! where the color comes from (iso_map_*)
     type(field_ref) :: mapref ! field whose values color the surface (id = -1: none chosen yet)
     character(len=iso_explen) :: mapexpr = "" ! expression whose values color the surface
     character(len=iso_explen) :: maperr = "" ! why that expression could not be used (empty = it could)
     integer :: icmap = iso_cmap_seq ! colormap (index into iw_cmap_name)
     logical :: icmap_auto = .true. ! colormap follows the values (sequential/diverging) until the user picks one
     real*8 :: maprange(2) = (/0d0,1d0/) ! values at the two ends of the colormap
     logical :: maprange_auto = .true. ! range follows the values on the surface until the user sets it
     real*8, allocatable :: mapval(:) ! values of the map field at the vertices (nv)
     logical, allocatable :: mapok(:) ! whether each vertex has a value: it is inside the map field's domain, or
                                      ! the expression can be evaluated there (nv)
     logical :: mapoutdomain = .false. ! some vertices fell outside the map field's domain
     type(dl_mesh) :: mesh ! the cached triangulation
     logical :: built = .false. ! whether mesh holds a triangulation
     real*8 :: isoval_built = 0d0 ! isovalue the mesh was built at
     integer*8 :: imap_built = -1 ! what the values were evaluated for: the data of the map field, or the fields
                                  ! of the system for an expression (field_values_key; -1 = none)
     character(len=iso_explen) :: mapexpr_built = "" ! expression the values were evaluated for
     ! state the vertex colors were computed for; a change here recolors the mesh
     integer :: icmap_built = -1
     real*8 :: maprange_built(2) = 0d0
     ! the group (rep_isosurface%lbl) of each vertex (nv), cached for the
     ! labels of generation grp_gen and this mesh
     integer, allocatable :: grp(:)
     integer :: grp_gen = -1
   contains
     procedure :: set_map_field => iso_slot_set_map_field ! color by the values of a field
  end type iso_slot
  public :: iso_slot

  !> Isosurface display options (reptype_isosurface; accessed as r%iso%...)
  type rep_isosurface
     ! user options
     type(field_ref) :: fref ! field for the isosurface
     ! the quantity: a property of the field (nti, as in LINE, PLANE
     ! and CUBE) or an arithmetic expression (if isexpr; checked as it
     ! is typed, into exprerr). The native grid, the MO selection, and
     ! the default isovalue from the grid statistics are for the plain
     ! value of the field only
     logical :: isexpr = .false.
     integer :: nti = 0
     character(len=1024) :: expr = ""
     character(len=1024) :: exprerr = ""
     real*8 :: costest = -1d0 ! measured cost of the expression (s/point; negative = unknown; not saved)
     integer*8, allocatable :: costkey(:) ! the quantity costest was measured for (quant_key; unallocated = not tried)
     logical :: isoval_pending = .false. ! the level of the isosurface is chosen from the first samples
                                         ! (a quantity other than the value has no cheap statistics; not saved)
     integer :: imosel = 0 ! sample a molecular orbital of the field instead of the field itself:
                           ! an id_mo_* selector from the types module (all negative), or 0 = the field
     integer :: imoidx = 0 ! MO index accompanying imosel (id_mo_a, id_mo_b, id_mo_id)
     integer :: ilevel = iso_level_def ! staged grid coarseness level (0=native, 1..4=named, 5=custom)
     integer :: icustom = iso_custom_npts ! how the staged custom grid is given (iso_custom_*)
     integer :: nptscustom(3) = iso_npts_custom_min ! staged custom grid dimensions (ilevel = custom, points
                                  ! mode). Seeded valid, and re-seeded from the grid on screen when the custom
                                  ! level is picked
     real*8 :: ptsangcustom = iso_level_ptsang(iso_level_def) ! staged custom grid resolution (ilevel =
                                  ! custom, resolution mode; points/ang). Seeded and re-seeded like nptscustom
     integer :: iregion = iso_region_cell ! staged region mode (iso_region_*)
     real*8 :: rgn_x(3,0:3) = 0d0 ! staged region coordinates: origin/corner/center (column 0) and far
                                  ! corner, edge endpoints, or half-lengths (columns 1-3); fractional or
                                  ! user-frame ang, per mode. The cube's single half-length is stored
                                  ! replicated across column 1, so all consumers read it generically.
     integer :: nptsxyz(3) = 0 ! applied sampling grid; all-zero = native grid (grid fields
                               ! over the whole cell) or not yet generated (sampled fields)
     integer :: iregion_ap = iso_region_cell ! applied region mode (read only as whole-cell vs not)
     real*8 :: rgn_x_ap(3,0:3) = 0d0 ! applied region coordinates (user units per mode; the
                                     ! cell-frame box is derived at build time so it tracks cell edits)
     integer :: niso = 0 ! number of isosurfaces
     type(iso_slot), allocatable :: slot(:) ! the isosurfaces (niso of them)
     integer, allocatable :: lbl(:,:,:) ! grouping of the sampled grid points (0 or unallocated = none; set_groups)
     integer :: lblgen = 0 ! generation of the grouping, new each time it is set
     integer :: ihighlight = 0 ! group drawn in rgbhl (0 = none)
     real(c_float) :: rgbhl(3) = iso_rgb_hl ! color of the highlighted group
     logical :: anchored = .false. ! the isosurfaces belong to a point of the crystal (xanchor; the basin of an
                                   ! atom): if they are not periodic, they are drawn where the view draws the
                                   ! point (the display cell window), once per cell shown, as an atom is.
                                   ! Ends with a new field (set_field)
     real*8 :: xanchor(3) = 0d0 ! that point (cryst. coords.), in the cell the field has the surface in
     integer :: isel = 1 ! isosurface whose options are shown under the table in the editor
     integer :: ihighlight_built = -1 ! highlighted group the vertex colors were made for
     integer*8, allocatable :: qkey_built(:) ! the quantity the samples were taken for (quant_key; unallocated = never)
     character(len=:), allocatable :: expr_built ! ... and its expression
     integer :: imosel_built = 0 ! MO selector when the samples were taken
     integer :: imoidx_built = 0 ! MO index when the samples were taken
     integer :: nptsxyz_built(3) = -1 ! applied grid the samples were taken on
     integer :: iregion_built = -1 ! applied region mode the samples were taken on
     real*8 :: rgn_x_built(3,0:3) = 0d0 ! applied region coordinates the samples were taken on
     logical :: per0_built = .false. ! whether the built meshes are periodic (whole cell of a crystal,
                                     ! non-partial data); gates the periodic replication and its editor UI
     integer :: ioff_built(3) = 0 ! grid points the periodic meshes are shifted by (display_cell_window)
     logical :: outdomain = .false. ! some samples fell outside the field's domain (zeroed) in the last build
     real*8 :: time_built = -1d0 ! time the meshes were built (vs sysc timelastchange)
     real*8 :: frange(2) = (/1d0,-1d0/) ! min/max of the data backing the mesh; invalid if frange(1) > frange(2)
     ! histogram of the data backing the mesh, ready to plot as a staircase (2 points per bin):
     ! hist_x in field units, hist_y = number of points in the bin. Stamped with the build, like frange
     ! one staircase per axis scale (hscale_*): the bins are uniform in the transformed
     ! variable, so the bars match whichever axis the user selects
     real(c_double), allocatable :: hist_x(:,:) ! (2*iso_nhist,hscale_num); allocated if nhist > 0
     real(c_double), allocatable :: hist_y(:,:) ! (2*iso_nhist,hscale_num)
     logical :: hist_have(hscale_num) = .false. ! which scales the data allow
     real*8 :: hist_range(2,hscale_num) = 0d0 ! bin limits of each, in transformed units
     integer :: nhist = 0 ! number of staircase points (0 = no histogram yet)
     integer :: hist_xscale = 0 ! user: value-axis scale (0 = follow the suggested default)
     integer :: hist_yscale = hscale_log ! user: count-axis scale
     ! fraction of the integral of |f| (hist_q) and of the whole box volume (hist_v) at or above
     ! the lower edge of each bin, for the readout of what the current isovalue encloses. Binned
     ! logarithmically in |f| over hist_cumrange (log10 limits), independently of the staircase
     ! above: the display bins follow the axis on screen, and near zero those are too coarse
     real*8, allocatable :: hist_q(:) ! (iso_nhist); allocated if nhist > 0
     real*8, allocatable :: hist_v(:) ! (iso_nhist)
     real*8 :: hist_cumrange(2) = 0d0
     real*8, allocatable :: ff(:,:,:) ! cached field samples (non-grid fields; keyed by the *_built keys)
     ! (the samples, groups, meshes, map values, histogram, and the keys
     ! that describe them are the caches of the object: keep iso_cache and
     ! iso_cache_take/put in sync with them)
   contains
     procedure :: set_field => iso_set_field ! select a field: default isovalue + grid level + applied dims
     procedure :: set_quantity => iso_set_quantity ! a new quantity of the field: default isovalue + grid level + applied dims
     procedure :: edit_expr => iso_edit_expr ! the expression was edited: keep the levels, defer the sampling
     procedure :: isvalue => iso_isvalue ! whether the quantity is the plain value of the field
     procedure :: nativeok => iso_nativeok ! whether the native grid is available (the value of a grid field)
     procedure :: domain_field => iso_domain_field ! the field whose domain limits the sampling (-1 = none)
     procedure :: quant_stale => iso_quant_stale ! whether the samples were taken for another quantity
     procedure :: add_iso => iso_add_iso ! add an isosurface (isovalue and color chosen if not given)
     procedure :: del_iso => iso_del_iso ! remove an isosurface
     procedure :: apply_grid => iso_apply_grid ! commit a staged grid + region as the applied state
     procedure :: autogrid => iso_autogrid ! stage and apply the finest grid the field can afford
     procedure :: staged_grid_size => iso_staged_grid_size ! dimensions a level gives over the staged options
     procedure :: staged_box_lengths => iso_staged_box_lengths ! edge lengths of the box the staged options sample
     procedure :: measure_cost => iso_measure_cost ! seconds per point of the staged sampling (the field's measured cost)
     procedure :: grid_isapplied => iso_grid_isapplied ! whether a staged grid + region is already applied
     procedure :: sampled_box => iso_sampled_box ! the box sampled by the applied state (domain policy)
     procedure :: isgenerated => iso_isgenerated ! whether the applied state describes a generated isosurface
     procedure :: stamp_histogram => iso_stamp_histogram ! recompute the value range and histogram from data
     procedure :: stamp_built => iso_stamp_built ! stamp the keys that say the samples are current
     procedure :: set_samples => iso_set_samples ! install externally supplied field samples
     procedure :: set_groups => iso_set_groups ! install a grouping of the grid points (moved in)
     procedure :: clear_groups => iso_clear_groups ! drop the grouping and the highlight
     procedure :: sample => iso_sample ! sample the field (or an MO) on a given grid and region
     procedure :: mo_request => iso_mo_request ! the field-evaluation request that samples the selected MO
     procedure :: cache_take => iso_cache_take ! move the caches out (to copy the settings alone)
     procedure :: cache_put => iso_cache_put ! move caches back in, or mark them as missing
  end type rep_isosurface
  public :: rep_isosurface

  !> The caches of an isosurface object (rep_isosurface), held while
  !> its settings are copied for the undo history: the field samples,
  !> the groups, the triangulations and map values of the isosurfaces,
  !> the histogram, and the keys that say what they were made for. Keep
  !> in sync with the caches of rep_isosurface.
  type iso_cache
     logical :: have = .false. ! it holds the caches of an object
     real*8, allocatable :: ff(:,:,:)
     integer, allocatable :: lbl(:,:,:)
     type(iso_slot), allocatable :: slot(:) ! only the mesh, map values, and keys of each
     real(c_double), allocatable :: hist_x(:,:), hist_y(:,:)
     real*8, allocatable :: hist_q(:), hist_v(:)
     integer*8, allocatable :: qkey_built(:)
     character(len=:), allocatable :: expr_built
     integer :: imosel_built = 0, imoidx_built = 0
     integer :: ihighlight_built = -1, nptsxyz_built(3) = -1, iregion_built = -1
     real*8 :: rgn_x_built(3,0:3) = 0d0
     logical :: per0_built = .false., outdomain = .false.
     integer :: ioff_built(3) = 0
     real*8 :: time_built = -1d0
     real*8 :: frange(2) = 0d0
     logical :: hist_have(hscale_num) = .false.
     real*8 :: hist_range(2,hscale_num) = 0d0
     real*8 :: hist_cumrange(2) = 0d0
     integer :: nhist = 0
  end type iso_cache
  public :: iso_cache

  ! critical point names by type (typind; the (3,-3) CPs other than the
  ! nuclei are the non-nuclear attractors) and default sphere radius
  ! (0.15 Å, in bohr)
  character(len=*), parameter, public :: cps_name(0:3) = (/character(len=32) ::&
     "Non-nuclear attractor (NNA)","Bond critical point (BCP)",&
     "Ring critical point (RCP)","Cage critical point (CCP)"/)
  character(len=*), parameter, public :: cps_abbrev(0:3) = (/"NNA","BCP","RCP","CCP"/)
  character(len=*), parameter, public :: cps_letter(0:3) = (/"n","b","r","c"/)
  real(c_float), parameter, public :: cps_rad_def = real(0.15d0 / bohrtoa,c_float)

  !> Critical point display options (reptype_cps; accessed as r%cps%...).
  !> The non-nuclear CPs of field ifield are drawn as spheres; index
  !> 0:3 of show, rgb, and rad is the CP type (typind: n, b, r, c).
  !> The sphere radius is radscale * rad(type).
  type rep_cps
     type(field_ref) :: fref ! field whose critical points are drawn
     logical :: show(0:3) = .true. ! show the CPs of this type
     real(c_float) :: rgb(3,0:3) = 1._c_float ! color of each CP type
     real(c_float) :: rad(0:3) = cps_rad_def ! sphere radius of each CP type (bohr)
     real(c_float) :: radscale = 1._c_float ! scale factor for all radii
     integer :: ihover(2) = 0 ! CP under the mouse in the critical points window, drawn highlighted: (i, 0) all cell copies of symmetry-unique CP i, (0, icp) cell CP icp
  end type rep_cps

  ! default radius of the gradient path tubes (0.04 Å, in bohr)
  real(c_float), parameter, public :: gpaths_rad_def = real(0.04d0 / bohrtoa,c_float)

  ! gradient path drawing styles
  integer, parameter, public :: gpaths_style_tube = 0 ! continuous tube (cylinders between the points)
  integer, parameter, public :: gpaths_style_beads = 1 ! a string of spheres (one per point)

  ! kinds of traced gradient path groups (gpaths_trace%kind)
  integer, parameter, public :: gtrace_point = 1 ! paths up and/or down from a point
  integer, parameter, public :: gtrace_sphere = 2 ! a sphere of paths leaving an NCP or a CCP
  integer, parameter, public :: gtrace_axis = 3 ! the axial and/or in-plane paths of a BCP or an RCP
  integer, parameter, public :: gtrace_rings = 4 ! the ring paths of all the RCPs (RCP to CCP)

  ! paths of a BCP/RCP seed (gpaths_trace%iup for gtrace_axis)
  integer, parameter, public :: gtrace_axis_both = 0 ! the axial and the in-plane paths
  integer, parameter, public :: gtrace_axis_axial = 1 ! the two axial paths (bond paths of a BCP, ring paths of an RCP)
  integer, parameter, public :: gtrace_axis_plane = 2 ! the paths in the plane (interatomic surface of a BCP, ring surface of an RCP)

  !> A traced gradient path, in crystallographic coordinates
  !> (continuous along the path), with the field value at each point,
  !> and its initial direction and sense (its source is the site).
  !> If it ends at a CP, cend/clend give the cell CP and lattice vector
  !> for each copy of its site (the cell CPs 1..ncel are the nuclei).
  type gpaths_tpath
     integer :: n = 0 ! number of points
     real*8, allocatable :: x(:,:) ! points (3,n), crystallographic
     real*8, allocatable :: f(:) ! field value at the points (n)
     real*8 :: dir(3) = 0d0 ! initial direction (Cartesian unit vector; zero = along the gradient)
     integer :: iup = 1 ! direction of the path (+1 up, -1 down)
     integer :: icpend = 0 ! symmetry-unique CP at the end of the path (0 = none)
     integer, allocatable :: cend(:) ! cell CP at the end of each copy (ncopy; 0 = none)
     integer, allocatable :: clend(:,:) ! lattice vector of that CP (3,ncopy)
  end type gpaths_tpath
  public :: gpaths_tpath

  !> The paths traced from one seed position (site) of a trace group,
  !> and the copies of the site that are drawn. Each copy is an affine
  !> map in crystallographic coordinates (x -> cop(:,1:3,k) * x +
  !> cop(:,4,k)) that takes the site into the unit cell: the identity
  !> (with a lattice translation), or a symmetry operation.
  type gpaths_site
     real*8 :: x(3) = 0d0 ! seed position (crystallographic)
     integer :: icp = 0 ! symmetry-unique CP at the seed (0 = a point)
     integer :: ncopy = 0 ! number of copies
     integer, allocatable :: icel(:) ! cell CP of each copy (ncopy; 0 = a point)
     real*8, allocatable :: cop(:,:,:) ! affine maps of the copies (3,4,ncopy)
     integer :: npath = 0 ! number of paths
     type(gpaths_tpath), allocatable :: path(:) ! the paths (npath)
  end type gpaths_site
  public :: gpaths_site

  !> A group of gradient paths traced with the Trace Gradient Paths
  !> tool (one Trace): the recipe (kind, seed and options, as in
  !> FLUXPRINT), the style of its paths, and the paths, by site. The
  !> recipe is enough to trace them again (scene files keep only the
  !> recipe and the style).
  type gpaths_trace
     integer*8 :: uid = 0 ! unique id (new_uid), matches the paths in a gpaths_cache
     ! recipe
     integer :: kind = gtrace_point ! kind of seed (gtrace_*)
     real*8 :: x(3) = 0d0 ! seed point, or position of the seed cell CP (crystallographic)
     integer :: iup = 0 ! point: +1 up, -1 down, 0 both; BCP/RCP: gtrace_axis_*
     integer :: ntheta = 8 ! sphere: number of azimuthal angles
     integer :: nphi = 5 ! sphere: number of polar angles
     integer :: npts = 24 ! BCP/RCP: number of paths in the plane
     integer :: method = 0 ! BCP/RCP: starting angles in the plane (flux_method_*)
     integer :: ipath = 0 ! BCP/RCP axial: only the path along +axis (1) or -axis (2); 0 = both
     logical :: sym = .true. ! draw all the symmetry-equivalent copies of the seed
     ! style: of all the copies (that of the copies after a trace), and
     ! of each copy, numbered through the sites (ncopy; fill_copies)
     real(c_float) :: rgb(3) = 1._c_float ! color of the paths
     real(c_float) :: rad = 0.04_c_float ! tube or sphere radius (bohr)
     logical :: shown = .true. ! whether the paths are drawn
     integer :: ncopy = 0 ! number of copies of all the sites
     real(c_float), allocatable :: crgb(:,:) ! color of each copy (3,ncopy)
     real(c_float), allocatable :: crad(:) ! radius of each copy (ncopy, bohr)
     logical, allocatable :: cshown(:) ! whether each copy is shown (ncopy)
     character(len=:), allocatable :: label ! description of the paths, after the seed CP (if any)
     integer :: npath = 0 ! number of drawn paths (all sites and copies)
     ! the paths
     logical :: traced = .false. ! the paths have been traced
     integer :: nsite = 0 ! number of sites
     type(gpaths_site), allocatable :: site(:) ! the sites (nsite)
   contains
     procedure :: make_seeds => gpaths_trace_make_seeds ! the seeds of the paths from a site
     procedure :: fill_copies => gpaths_trace_fill_copies ! the style of each copy, if their number changed
  end type gpaths_trace
  public :: gpaths_trace

  !> The paths of the traced groups of a gradient paths object, moved
  !> out of it around a copy of the object (an undo snapshot), so that
  !> the copies keep only the recipes and styles (gpaths_cache_take,
  !> gpaths_cache_put).
  type gpaths_cache
     type(gpaths_trace), allocatable :: t(:)
  end type gpaths_cache
  public :: gpaths_cache

  !> Gradient path display options (reptype_gpaths; accessed as
  !> r%gpaths%...). The gradient paths of field ifield (for now the
  !> bond paths of its BCPs, from AUTO or the CP checkpoint, f%cpgp)
  !> are drawn as tubes or strings of spheres. Each path (j = 1,2 of
  !> the symmetry-unique CP i) has its own color prgb(:,j,i) and radius
  !> prad(j,i); rgb and rad are the global values the editor applies to
  !> all of them, and the values of the paths after a reset. If
  !> showends, the atoms at the ends of the bond paths are drawn too,
  !> with this object's atom colors and radii (r%atoms%style).
  type rep_gpaths
     type(field_ref) :: fref ! field whose gradient paths are drawn
     real(c_float) :: rgb(3) = 1._c_float ! color of all paths (global)
     real(c_float) :: rad = gpaths_rad_def ! tube or sphere radius of all paths (global, bohr)
     integer :: style = gpaths_style_tube ! drawing style (gpaths_style_*)
     logical :: showends = .false. ! draw the atoms at the ends of the bond paths
     integer :: pfield = -1 ! field of the per-path values
     real*8 :: ptime = -1d0 ! time of the last check of the per-path values
     real*8, allocatable :: pcpx(:,:) ! positions of the cell CPs the values are for (3,ncpcel)
     real(c_float), allocatable :: prgb(:,:,:) ! color of each cell path (3,2,ncpcel)
     real(c_float), allocatable :: prad(:,:) ! radius of each cell path (2,ncpcel, bohr)
     logical, allocatable :: pshown(:,:) ! whether each cell path is shown (2,ncpcel)
     integer, allocatable :: pfirst(:) ! (ncp+1), cell copies of each symmetry-unique CP i: pcopy(pfirst(i):pfirst(i+1)-1)
     integer, allocatable :: pcopy(:) ! (ncpcel)
     integer :: ihover(3) = 0 ! path under the mouse in the editor tables, drawn highlighted: ! (j, symmetry-unique CP i, 0) highlights all its cell copies, ! (j, 0, cell CP icp) that one (0 = none)
     integer :: tablecell = 0 ! editor table: paths of the symmetry-unique CPs (0) or of the cell CPs (1)
     real(c_float) :: fthr = 0.01_c_float ! editor: field value at the BCP that selects paths above/below it
     ! the traced gradient path groups (Trace Gradient Paths tool), for
     ! field tfield with data tcuid, geometry revision trev and the CP list
     ! at time ttime; they are dropped if any of these changes
     integer :: ntrace = 0 ! number of groups
     type(gpaths_trace), allocatable :: trace(:) ! the groups (ntrace)
     integer :: tfield = 0
     integer*8 :: tcuid = 0
     integer :: trev = -1
     real*8 :: ttime = -1d0
     integer :: thover(2) = 0 ! group (1) and copy (2; 0 = all) under the mouse in the table of the edit window, drawn highlighted (0 = none)
   contains
     procedure :: reset_paths => gpaths_reset_paths
     procedure :: paths_ok => gpaths_paths_ok
     procedure :: fill_rgb => gpaths_fill_rgb
     procedure :: apply_style => gpaths_apply_style
     procedure :: path_end => gpaths_path_end
     procedure :: add_trace => gpaths_add_trace
     procedure :: remove_trace => gpaths_remove_trace
     procedure :: drop_traces => gpaths_drop_traces
     procedure :: run_trace => gpaths_run_trace
     procedure :: traces_stale => gpaths_traces_stale
     procedure :: cache_take => gpaths_cache_take
     procedure :: cache_put => gpaths_cache_put
  end type rep_gpaths
  public :: rep_gpaths
  public :: rep_cps

  !> Representation: objects to draw on the scene
  type representation
     ! main variables
     logical :: isinit = .false. ! whether the representation has been initialized
     logical :: shown = .false. ! true if the representation is currently shown
     integer :: type = reptype_none ! type of representation (atoms, cell,...)
     integer :: flavor = repflavor_unknown ! flavor of the representation
     integer :: id ! system ID
     integer :: iord = 0 ! representation order integer in menu (order only: identity is uid)
     integer*8 :: uid = 0 ! unique identifier (global new_uid): new for each object made, kept by its undo copies
     character(kind=c_char,len=:), allocatable :: name ! name of the representation
     ! transient-representation identity (owner > 0); unused in regular representations
     integer*8 :: owner = 0 ! unique identifier (uid) of the producer (owner) window; 0 = not transient
     integer :: itag = 0 ! producer-local content tag, for dedup/update-in-place
     logical :: armed = .false. ! re-armed this frame by the producer (otherwise reaped)
     logical :: preview = .false. ! an aid of the producer (markers, regions): left out of the exported images
     ! per-object option groups
     type(rep_display) :: disp ! periodicity override of the scene Display
     type(rep_atoms) :: atoms ! atom display options
     type(rep_bonds) :: bonds ! bond display options
     type(rep_labels) :: labels ! label display options
     type(rep_mols) :: mols ! per-molecule display options
     type(rep_unitcell) :: uc ! unit cell display options
     type(rep_axes) :: axes ! cartesian/crystallographic axes options
     type(rep_shapes) :: shapes ! geometric shapes options
     type(rep_planar) :: planar ! planar shapes options
     type(rep_symelem) :: symelem ! symmetry element options
     type(rep_poly) :: poly ! coordination polyhedra options
     type(rep_text) :: text ! text annotation options
     type(rep_measure) :: measure ! measurement options
     type(rep_isosurface) :: iso ! isosurface options
     type(rep_cps) :: cps ! critical point options
     type(rep_gpaths) :: gpaths ! gradient path options
     type(rep_legend) :: legend ! legend options
     type(rep_scalebar) :: scalebar ! scale bar options
     type(rep_colorbar) :: colorbar ! color bar options
     type(rep_slice) :: slice ! plane map options
     type(rep_wscell) :: ws ! Wigner-Seitz cell options
     type(rep_latvec) :: lv ! lattice vectors options
     type(rep_skpoints) :: skp ! special k-points options
     type(rep_kpath) :: kpath ! k-path options
     type(rep_guest) :: guest ! guest system options
     type(rep_surface) :: surf ! surface options
   contains
     procedure :: init => representation_init
     procedure :: set_defaults => representation_set_defaults
     procedure :: end => representation_end
     procedure :: update => update_styles
     procedure :: atoms_atprop_colors => representation_atoms_atprop_colors ! atom colors from an atomic property
     procedure :: add_draw_elements
     procedure :: add_guest_elements
     procedure :: guest_ok => representation_guest_ok ! the guest system of a guest object is there
     procedure :: guest_set_system => representation_guest_set_system ! another guest system, in its own coordinates
     procedure :: guest_paired => representation_guest_paired ! the guest crystal is drawn by the pairs of its atoms
     procedure :: surface_set_region => representation_surface_set_region ! the region a surface object draws
     procedure :: surface_value_range => representation_surface_value_range ! range of the values that color a surface object
     procedure :: reset_all_styles
     procedure :: uses_periodicity => representation_uses_periodicity
     procedure :: xfer_json => representation_xfer_json ! options or style rows to/from a JSON object (scene files)
  end type representation
  public :: representation

  public :: iso_default_isovalue
  public :: atprop_region_rgb
  public :: colormap_auto
  public :: colormap_colors
  public :: iso_slot_hascolors
  public :: atoms_hascolors
  public :: colorbar_rep
  public :: colorbar_source
  public :: colorbar_candidate
  public :: colorbar_hascolors
  public :: colorbar_slot
  public :: iso_slot_index
  public :: rep_slot_of
  public :: iso_grid_size
  public :: iso_stage_grid_size
  public :: iso_stage_box_lengths
  public :: iso_level_label
  public :: iso_isgridfield
  public :: iso_box_lengths
  public :: iso_auto_ptsang
  public :: iso_ptsang_from_npts
  public :: iso_region_to_box
  public :: iso_region_seed
  public :: iso_region_point_from_cart
  public :: coordpoly_classify_species
  public :: reptype_is_atombased
  public :: wscell_geometry
  public :: recip_points
  public :: recip_scale
  public :: reptype_is_recip
  public :: hpkot_label
  public :: skpoints_shown
  public :: kpath_seed
  public :: kpath_insert
  public :: kpath_delete
  public :: kpath_move
  public :: kpath_write
  public :: lattice_points
  public :: display_cell_window
  public :: wscell_isdrawn
  public :: point_in_list
  public :: labels_row
  public :: cps_field
  public :: cps_field_default
  public :: field_has_cps
  public :: cp_wyckoff
  public :: vibration_arrow_shapes
  public :: shape_differs
  public :: shapes_template
  public :: text_template
  public :: measure_append
  public :: measure_delete
  public :: measure_find
  public :: text_append
  public :: text_delete
  public :: text_copy_style
  public :: shapes_append
  public :: shapes_delete
  public :: shape_copy_style
  public :: surface_copy_style
  public :: surface_clear_drawn
  public :: shape_proportions
  public :: arrow_headl_fraction
  public :: planar_isclosed
  public :: planar_haspoints
  public :: planar_path
  public :: planar_handles
  public :: planar_drag_handle
  public :: planar_move
  public :: planar_hit
  public :: planar_simplify
  public :: planar_rotation_handle
  public :: planar_template
  public :: planar_curve_default_bend
  public :: planar_append
  public :: planar_tessellate
  public :: planar_delete
  public :: planar_copy_style

  ! module procedure interfaces
  interface
     module function representation_uses_periodicity(r) result(ok)
       class(representation), intent(in) :: r
       logical :: ok
     end function representation_uses_periodicity
     module function field_has_cps(isys,k,withpaths) result(ok)
       integer, intent(in) :: isys, k
       logical, intent(in), optional :: withpaths
       logical :: ok
     end function field_has_cps
     module subroutine cp_wyckoff(isys,ifield,wyc)
       integer, intent(in) :: isys, ifield
       character*1, allocatable, intent(out) :: wyc(:)
     end subroutine cp_wyckoff
     module function cps_field(isys,withpaths) result(ifield)
       integer, intent(in) :: isys
       logical, intent(in), optional :: withpaths
       integer :: ifield
     end function cps_field
     module function cps_field_default(isys,withpaths) result(ifield)
       integer, intent(in) :: isys
       logical, intent(in), optional :: withpaths
       integer :: ifield
     end function cps_field_default
     module function reptype_is_atombased(itype) result(ok)
       integer, intent(in) :: itype
       logical :: ok
     end function reptype_is_atombased
     module subroutine lattice_points(isys,lattice,disp,ovr,np,ipt,margin)
       integer, intent(in) :: isys
       integer, intent(in) :: lattice
       type(scene_display), intent(in) :: disp
       type(rep_display), intent(in) :: ovr
       integer, intent(out) :: np
       integer, allocatable, intent(inout) :: ipt(:,:)
       integer, intent(in), optional :: margin
     end subroutine lattice_points
     module function display_cell_window(isys,disp,ovr) result(s)
       integer, intent(in) :: isys
       type(scene_display), intent(in) :: disp
       type(rep_display), intent(in) :: ovr
       real*8 :: s(3)
     end function display_cell_window
     module function wscell_isdrawn(ws,x) result(ok)
       type(rep_wscell), intent(in) :: ws
       real*8, intent(in) :: x(3)
       logical :: ok
     end function wscell_isdrawn
     module function point_in_list(pts,x) result(ok)
       real*8, allocatable, intent(in) :: pts(:,:)
       real*8, intent(in) :: x(3)
       logical :: ok
     end function point_in_list
     module subroutine wscell_geometry(isys,lattice,nf,nv,nside,iside,xv,recip)
       integer, intent(in) :: isys
       integer, intent(in) :: lattice
       integer, intent(out) :: nf, nv
       integer, allocatable, intent(inout) :: nside(:), iside(:,:)
       real*8, allocatable, intent(inout) :: xv(:,:)
       logical, intent(in), optional :: recip
     end subroutine wscell_geometry
     module subroutine recip_points(isys,lattice,n,np,ipt)
       integer, intent(in) :: isys
       integer, intent(in) :: lattice
       integer, intent(in) :: n
       integer, intent(out) :: np
       integer, allocatable, intent(inout) :: ipt(:,:)
     end subroutine recip_points
     module function recip_scale(c) result(s)
       type(crystal), intent(in) :: c
       real*8 :: s
     end function recip_scale
     module function hpkot_label(lbl) result(str)
       character*(*), intent(in) :: lbl
       character(len=:), allocatable :: str
     end function hpkot_label
     module subroutine skpoints_shown(hide,lbl,xk,xkeq,ieq,shown,shownimg)
       character(len=8), allocatable, intent(in) :: hide(:)
       character(len=8), intent(in) :: lbl(:)
       real*8, intent(in) :: xk(:,:)
       real*8, intent(in) :: xkeq(:,:)
       integer, intent(in) :: ieq(:)
       logical, allocatable, intent(inout) :: shown(:)
       logical, allocatable, intent(inout), optional :: shownimg(:)
     end subroutine skpoints_shown
     module subroutine kpath_seed(kp,isys)
       type(rep_kpath), intent(inout) :: kp
       integer, intent(in) :: isys
     end subroutine kpath_seed
     module subroutine kpath_insert(kp,pt,ipos)
       type(rep_kpath), intent(inout) :: kp
       type(kpath_point), intent(in) :: pt
       integer, intent(in) :: ipos
     end subroutine kpath_insert
     module subroutine kpath_delete(kp,idel)
       type(rep_kpath), intent(inout) :: kp
       integer, intent(in) :: idel
     end subroutine kpath_delete
     module subroutine kpath_move(kp,i,j)
       type(rep_kpath), intent(inout) :: kp
       integer, intent(in) :: i, j
     end subroutine kpath_move
     module subroutine kpath_write(kp,isys,lu)
       type(rep_kpath), intent(in) :: kp
       integer, intent(in) :: isys
       integer, intent(in) :: lu
     end subroutine kpath_write
     module function reptype_is_recip(itype) result(ok)
       integer, intent(in) :: itype
       logical :: ok
     end function reptype_is_recip
     module function labels_row(r,iat) result(idl)
       type(representation), intent(in) :: r
       integer, intent(in) :: iat
       integer :: idl
     end function labels_row
     module function text_template(p,ipl) result(t)
       type(rep_text), intent(in) :: p
       integer, intent(in) :: ipl
       type(text_item) :: t
     end function text_template
     module subroutine text_append(p,t)
       type(rep_text), intent(inout) :: p
       type(text_item), intent(in) :: t
     end subroutine text_append
     module subroutine text_delete(p,idel)
       type(rep_text), intent(inout) :: p
       integer, intent(in) :: idel
     end subroutine text_delete
     module subroutine text_copy_style(dst,src)
       type(text_item), intent(inout) :: dst
       type(text_item), intent(in) :: src
     end subroutine text_copy_style
     module function shapes_template(p,ikind) result(sh)
       type(rep_shapes), intent(in) :: p
       integer, intent(in) :: ikind
       type(rep_shape) :: sh
     end function shapes_template
     module subroutine shapes_append(p,sh)
       type(rep_shapes), intent(inout) :: p
       type(rep_shape), intent(in) :: sh
     end subroutine shapes_append
     module subroutine shapes_delete(p,idel)
       type(rep_shapes), intent(inout) :: p
       integer, intent(in) :: idel
     end subroutine shapes_delete
     module subroutine shape_copy_style(dst,src)
       type(rep_shape), intent(inout) :: dst
       type(rep_shape), intent(in) :: src
     end subroutine shape_copy_style
     module subroutine surface_copy_style(dst,src)
       type(rep_surface), intent(inout) :: dst
       type(rep_surface), intent(in) :: src
     end subroutine surface_copy_style
     module subroutine surface_clear_drawn(sf)
       type(rep_surface), intent(inout) :: sf
     end subroutine surface_clear_drawn
     module function arrow_headl_fraction(len,headrad) result(headl)
       real*8, intent(in) :: len, headrad
       real*8 :: headl
     end function arrow_headl_fraction
     module subroutine shape_proportions(sh)
       type(rep_shape), intent(inout) :: sh
     end subroutine shape_proportions
     module function shape_differs(a,b) result(ok)
       type(rep_shape), intent(in) :: a
       type(rep_shape), intent(in) :: b
       logical :: ok
     end function shape_differs
     module function planar_isclosed(sh) result(ok)
       type(planar_shape), intent(in) :: sh
       logical :: ok
     end function planar_isclosed
     module function planar_haspoints(sh) result(ok)
       type(planar_shape), intent(in) :: sh
       logical :: ok
     end function planar_haspoints
     module subroutine planar_path(sh,n,x)
       type(planar_shape), intent(in) :: sh
       integer, intent(out) :: n
       real*8, allocatable, intent(inout) :: x(:,:)
     end subroutine planar_path
     module subroutine planar_handles(sh,nh,xh)
       type(planar_shape), intent(in) :: sh
       integer, intent(out) :: nh
       real*8, allocatable, intent(inout) :: xh(:,:)
     end subroutine planar_handles
     module function planar_rotation_handle(sh) result(ih)
       type(planar_shape), intent(in) :: sh
       integer :: ih
     end function planar_rotation_handle
     module subroutine planar_drag_handle(sh,sh0,ih,x,constrain)
       type(planar_shape), intent(inout) :: sh
       type(planar_shape), intent(in) :: sh0
       integer, intent(in) :: ih
       real*8, intent(in) :: x(2)
       logical, intent(in) :: constrain
     end subroutine planar_drag_handle
     module subroutine planar_move(sh,d)
       type(planar_shape), intent(inout) :: sh
       real*8, intent(in) :: d(2)
     end subroutine planar_move
     module function planar_hit(sh,x,tol,onstroke) result(ok)
       type(planar_shape), intent(in) :: sh
       real*8, intent(in) :: x(2)
       real*8, intent(in) :: tol
       logical, intent(in) :: onstroke
       logical :: ok
     end function planar_hit
     module subroutine planar_simplify(n,x,tol)
       integer, intent(inout) :: n
       real*8, intent(inout) :: x(:,:)
       real*8, intent(in) :: tol
     end subroutine planar_simplify
     module subroutine planar_curve_default_bend(sh)
       type(planar_shape), intent(inout) :: sh
     end subroutine planar_curve_default_bend
     module function planar_template(p) result(sh)
       type(rep_planar), intent(in) :: p
       type(planar_shape) :: sh
     end function planar_template
     module subroutine planar_append(p,sh)
       type(rep_planar), intent(inout) :: p
       type(planar_shape), intent(in) :: sh
     end subroutine planar_append
     module subroutine planar_delete(p,idel)
       type(rep_planar), intent(inout) :: p
       integer, intent(in) :: idel
     end subroutine planar_delete
     module subroutine planar_copy_style(dst,src)
       type(planar_shape), intent(inout) :: dst
       type(planar_shape), intent(in) :: src
     end subroutine planar_copy_style
     module subroutine planar_tessellate(sh,obj)
       type(planar_shape), intent(in) :: sh
       type(scene_objects), intent(inout) :: obj
     end subroutine planar_tessellate
     module subroutine vibration_arrow_shapes(isys,disp,iqpt,ifreq,phase,length,templ,nshape,shape)
       integer, intent(in) :: isys
       type(scene_display), intent(in) :: disp
       integer, intent(in) :: iqpt
       integer, intent(in) :: ifreq
       real*8, intent(in) :: phase
       real*8, intent(in) :: length
       type(rep_shape), intent(in) :: templ
       integer, intent(out) :: nshape
       type(rep_shape), allocatable, intent(inout) :: shape(:)
     end subroutine vibration_arrow_shapes
     module function iso_default_isovalue(isys,ifield) result(isoval)
       integer, intent(in) :: isys
       integer, intent(in) :: ifield
       real*8 :: isoval
     end function iso_default_isovalue
     module function iso_slot_hascolors(s,isys) result(ok)
       type(iso_slot), intent(in) :: s
       integer, intent(in) :: isys
       logical :: ok
     end function iso_slot_hascolors
     module function iso_grid_size(isys,ilevel,ncustom,capped,ifield,box,ptsang) result(n)
       integer, intent(in) :: isys
       integer, intent(in) :: ilevel
       integer, intent(in), optional :: ncustom(3)
       logical, intent(out), optional :: capped
       integer, intent(in), optional :: ifield
       real*8, intent(in), optional :: box(3,0:3)
       real*8, intent(in), optional :: ptsang
       integer :: n(3)
     end function iso_grid_size
     module function iso_box_lengths(isys,ifield,box) result(alen)
       integer, intent(in) :: isys
       integer, intent(in), optional :: ifield
       real*8, intent(in), optional :: box(3,0:3)
       real*8 :: alen(3)
     end function iso_box_lengths
     module function iso_auto_ptsang(costest,alen,pamax) result(ppa)
       real*8, intent(in) :: costest
       real*8, intent(in) :: alen(3)
       real*8, intent(in) :: pamax
       real*8 :: ppa
     end function iso_auto_ptsang
     module function iso_ptsang_from_npts(ntot,alen) result(ppa)
       real*8, intent(in) :: ntot
       real*8, intent(in) :: alen(3)
       real*8 :: ppa
     end function iso_ptsang_from_npts
     module function iso_level_label(ilevel) result(str)
       integer, intent(in) :: ilevel
       character(len=:), allocatable :: str
     end function iso_level_label
     module function iso_mo_request(r) result(request)
       use types, only: field_evaluation_avail
       class(rep_isosurface), intent(in) :: r
       type(field_evaluation_avail) :: request
     end function iso_mo_request
     module subroutine iso_region_to_box(isys,iregion,x,box,ok)
       integer, intent(in) :: isys
       integer, intent(in) :: iregion
       real*8, intent(in) :: x(3,0:3)
       real*8, intent(out) :: box(3,0:3)
       logical, intent(out), optional :: ok
     end subroutine iso_region_to_box
     module subroutine iso_region_seed(isys,iregion,x,bboxbuf)
       integer, intent(in) :: isys
       integer, intent(in) :: iregion
       real*8, intent(out) :: x(3,0:3)
       real*8, intent(in), optional :: bboxbuf
     end subroutine iso_region_seed
     module subroutine iso_region_point_from_cart(isys,iregion,xc,x)
       integer, intent(in) :: isys
       integer, intent(in) :: iregion
       real*8, intent(in) :: xc(3)
       real*8, intent(out) :: x(3)
     end subroutine iso_region_point_from_cart
     module subroutine iso_apply_grid(iso,n,iregion,x)
       class(rep_isosurface), intent(inout) :: iso
       integer, intent(in) :: n(3)
       integer, intent(in) :: iregion
       real*8, intent(in) :: x(3,0:3)
     end subroutine iso_apply_grid
     module subroutine iso_autogrid(iso,isys)
       class(rep_isosurface), intent(inout) :: iso
       integer, intent(in) :: isys
     end subroutine iso_autogrid
     module function iso_stage_grid_size(isys,ifield,iregion,ilevel,icustom,nptscustom,ptsangcustom,box,capped) result(n)
       integer, intent(in) :: isys, ifield, iregion, ilevel, icustom
       integer, intent(in) :: nptscustom(3)
       real*8, intent(in) :: ptsangcustom
       real*8, intent(in) :: box(3,0:3)
       logical, intent(out), optional :: capped
       integer :: n(3)
     end function iso_stage_grid_size
     module function iso_stage_box_lengths(isys,ifield,iregion,box) result(alen)
       integer, intent(in) :: isys, ifield, iregion
       real*8, intent(in) :: box(3,0:3)
       real*8 :: alen(3)
     end function iso_stage_box_lengths
     module function iso_staged_grid_size(iso,isys,ilevel,box,capped,icustom) result(n)
       class(rep_isosurface), intent(in) :: iso
       integer, intent(in) :: isys
       integer, intent(in) :: ilevel
       real*8, intent(in) :: box(3,0:3)
       logical, intent(out), optional :: capped
       integer, intent(in), optional :: icustom
       integer :: n(3)
     end function iso_staged_grid_size
     module function iso_staged_box_lengths(iso,isys,box) result(alen)
       class(rep_isosurface), intent(in) :: iso
       integer, intent(in) :: isys
       real*8, intent(in) :: box(3,0:3)
       real*8 :: alen(3)
     end function iso_staged_box_lengths
     module function iso_measure_cost(iso,isys,measure) result(secs)
       class(rep_isosurface), intent(inout) :: iso
       integer, intent(in) :: isys
       logical, intent(in) :: measure
       real*8 :: secs
     end function iso_measure_cost
     module function iso_grid_isapplied(iso,n,iregion,x) result(isap)
       class(rep_isosurface), intent(in) :: iso
       integer, intent(in) :: n(3)
       integer, intent(in) :: iregion
       real*8, intent(in) :: x(3,0:3)
       logical :: isap
     end function iso_grid_isapplied
     module subroutine iso_sample_domain(isys,ifield,iregion,x,n,xmat,x0c,cmat,per0,pereval,ok)
       integer, intent(in) :: isys
       integer, intent(in) :: ifield
       integer, intent(in) :: iregion
       real*8, intent(in) :: x(3,0:3)
       integer, intent(in) :: n(3)
       real*8, intent(out) :: xmat(3,3)
       real*8, intent(out) :: x0c(3)
       real*8, intent(out) :: cmat(3,3)
       logical, intent(out) :: per0
       logical, intent(out) :: pereval
       logical, intent(out) :: ok
     end subroutine iso_sample_domain
     module subroutine iso_sampled_box(iso,isys,xmat,x0c,cmat,per0,pereval,ok)
       class(rep_isosurface), intent(in) :: iso
       integer, intent(in) :: isys
       real*8, intent(out) :: xmat(3,3)
       real*8, intent(out) :: x0c(3)
       real*8, intent(out) :: cmat(3,3)
       logical, intent(out) :: per0
       logical, intent(out) :: pereval
       logical, intent(out) :: ok
     end subroutine iso_sampled_box
     module subroutine iso_stamp_histogram(iso,ff)
       class(rep_isosurface), intent(inout) :: iso
       real*8, intent(in) :: ff(:,:,:)
     end subroutine iso_stamp_histogram
     module subroutine iso_cache_take(iso,c)
       class(rep_isosurface), intent(inout) :: iso
       type(iso_cache), intent(inout) :: c
     end subroutine iso_cache_take
     module subroutine iso_cache_put(iso,c)
       class(rep_isosurface), intent(inout) :: iso
       type(iso_cache), intent(inout) :: c
     end subroutine iso_cache_put
     module subroutine iso_stamp_built(iso,isys)
       class(rep_isosurface), intent(inout) :: iso
       integer, intent(in) :: isys
     end subroutine iso_stamp_built
     module subroutine iso_set_groups(iso,lbl)
       class(rep_isosurface), intent(inout) :: iso
       integer, allocatable, intent(inout) :: lbl(:,:,:)
     end subroutine iso_set_groups
     module subroutine iso_clear_groups(iso)
       class(rep_isosurface), intent(inout) :: iso
     end subroutine iso_clear_groups
     module subroutine iso_set_samples(iso,isys,ff,outdomain)
       class(rep_isosurface), intent(inout) :: iso
       integer, intent(in) :: isys
       real*8, intent(in) :: ff(:,:,:)
       logical, intent(in) :: outdomain
     end subroutine iso_set_samples
     module subroutine iso_sample(iso,isys,n,iregion,x,imosel,imoidx,ff,outdomain,ok)
       class(rep_isosurface), intent(in) :: iso
       integer, intent(in) :: isys
       integer, intent(in) :: n(3)
       integer, intent(in) :: iregion
       real*8, intent(in) :: x(3,0:3)
       integer, intent(in) :: imosel
       integer, intent(in) :: imoidx
       real*8, allocatable, intent(inout) :: ff(:,:,:)
       logical, intent(out) :: outdomain
       logical, intent(out) :: ok
     end subroutine iso_sample
     module function iso_isgenerated(iso,isys) result(gen)
       class(rep_isosurface), intent(in) :: iso
       integer, intent(in) :: isys
       logical :: gen
     end function iso_isgenerated
     module function iso_isgridfield(isys,ifield) result(isg)
       integer, intent(in) :: isys
       integer, intent(in) :: ifield
       logical :: isg
     end function iso_isgridfield
     module subroutine iso_set_field(iso,isys,ifield,value)
       class(rep_isosurface), intent(inout) :: iso
       integer, intent(in) :: isys
       integer, intent(in) :: ifield
       logical, intent(in), optional :: value
     end subroutine iso_set_field
     module subroutine iso_set_quantity(iso,isys)
       class(rep_isosurface), intent(inout) :: iso
       integer, intent(in) :: isys
     end subroutine iso_set_quantity
     module subroutine iso_edit_expr(iso)
       class(rep_isosurface), intent(inout) :: iso
     end subroutine iso_edit_expr
     module function iso_isvalue(iso) result(isv)
       class(rep_isosurface), intent(in) :: iso
       logical :: isv
     end function iso_isvalue
     module function iso_nativeok(iso,isys) result(ok)
       class(rep_isosurface), intent(in) :: iso
       integer, intent(in) :: isys
       logical :: ok
     end function iso_nativeok
     module function iso_domain_field(iso) result(ifield)
       class(rep_isosurface), intent(in) :: iso
       integer :: ifield
     end function iso_domain_field
     module function iso_quant_stale(iso,isys) result(stale)
       class(rep_isosurface), intent(in) :: iso
       integer, intent(in) :: isys
       logical :: stale
     end function iso_quant_stale
     module subroutine iso_slot_set_map_field(s,isys,ifield,icmap,maprange)
       class(iso_slot), intent(inout) :: s
       integer, intent(in) :: isys, ifield
       integer, intent(in), optional :: icmap
       real*8, intent(in), optional :: maprange(2)
     end subroutine iso_slot_set_map_field
     module subroutine iso_add_iso(iso,isoval,rgb)
       class(rep_isosurface), intent(inout) :: iso
       real*8, intent(in), optional :: isoval
       real(c_float), intent(in), optional :: rgb(3)
     end subroutine iso_add_iso
     module subroutine iso_del_iso(iso,i)
       class(rep_isosurface), intent(inout) :: iso
       integer, intent(in) :: i
     end subroutine iso_del_iso
     module subroutine representation_init(r,isys,itype,flavor,icount)
       class(representation), intent(inout) :: r
       integer, intent(in) :: isys
       integer, intent(in) :: itype
       integer, intent(in) :: flavor
       integer, intent(inout) :: icount(0:repflavor_NUM)
     end subroutine representation_init
     module subroutine representation_xfer_json(r,io,p,rows)
       use jsonxfer, only: json_xfer
       use json_module, only: json_value
       class(representation), intent(inout) :: r
       type(json_xfer), intent(inout) :: io
       type(json_value), pointer, intent(in) :: p
       logical, intent(in) :: rows
     end subroutine representation_xfer_json
     module subroutine representation_set_defaults(r,itype)
       class(representation), intent(inout) :: r
       integer, intent(in) :: itype
     end subroutine representation_set_defaults
     module function rep_axes_origin_cart(ax,c) result(x)
       class(rep_axes), intent(in) :: ax
       type(crystal), intent(in) :: c
       real*8 :: x(3)
     end function rep_axes_origin_cart
     module subroutine rep_axes_set_origin_cart(ax,c,x)
       class(rep_axes), intent(inout) :: ax
       type(crystal), intent(in) :: c
       real*8, intent(in) :: x(3)
     end subroutine rep_axes_set_origin_cart
     module function rep_axes_dirs(ax,c) result(u)
       class(rep_axes), intent(in) :: ax
       type(crystal), intent(in) :: c
       real*8 :: u(3,3)
     end function rep_axes_dirs
     module subroutine measurement_item_set_defaults(it,n)
       class(measurement_item), intent(inout) :: it
       integer, intent(in) :: n
     end subroutine measurement_item_set_defaults
     module subroutine measurement_item_set_anchor(it,k,isys,idx)
       class(measurement_item), intent(inout) :: it
       integer, intent(in) :: k, isys
       integer(c_int), intent(in) :: idx(4)
     end subroutine measurement_item_set_anchor
     module function measurement_item_anchors_xfrac(it,isys,xf) result(ok)
       class(measurement_item), intent(in) :: it
       integer, intent(in) :: isys
       real*8, intent(out) :: xf(3,4)
       logical :: ok
     end function measurement_item_anchors_xfrac
     module function measurement_item_matches(it,aidx,n) result(match)
       class(measurement_item), intent(in) :: it
       integer, intent(in) :: aidx(4,4)
       integer, intent(in) :: n
       logical :: match
     end function measurement_item_matches
     module subroutine measure_append(p,isys,aidx,n)
       type(rep_measure), intent(inout) :: p
       integer, intent(in) :: isys
       integer, intent(in) :: aidx(4,4)
       integer, intent(in) :: n
     end subroutine measure_append
     module subroutine measure_delete(p,idel)
       type(rep_measure), intent(inout) :: p
       integer, intent(in) :: idel
     end subroutine measure_delete
     module function measure_find(p,aidx,n,iskip) result(k)
       type(rep_measure), intent(in) :: p
       integer, intent(in) :: aidx(4,4)
       integer, intent(in) :: n
       integer, intent(in), optional :: iskip
       integer :: k
     end function measure_find
     module subroutine measurement_item_copy_style(dst,src)
       class(measurement_item), intent(inout) :: dst
       type(measurement_item), intent(in) :: src
     end subroutine measurement_item_copy_style
     module subroutine representation_end(r)
       class(representation), intent(inout) :: r
     end subroutine representation_end
     module subroutine representation_atoms_atprop_colors(r)
       class(representation), intent(inout) :: r
     end subroutine representation_atoms_atprop_colors
     module subroutine colormap_auto(vmin,vmax,icmap,icmap_auto,maprange,maprange_auto)
       real*8, intent(in) :: vmin, vmax
       integer, intent(inout) :: icmap
       logical, intent(in) :: icmap_auto
       real*8, intent(inout) :: maprange(2)
       logical, intent(in) :: maprange_auto
     end subroutine colormap_auto
     module subroutine colormap_colors(val,ok,icmap,icmap_auto,maprange,maprange_auto,rgb)
       real*8, intent(in) :: val(:)
       logical, intent(in) :: ok(:)
       integer, intent(inout) :: icmap
       logical, intent(in) :: icmap_auto
       real*8, intent(inout) :: maprange(2)
       logical, intent(in) :: maprange_auto
       real(c_float), intent(out) :: rgb(:,:)
     end subroutine colormap_colors
     module function colormap_rgb(lut,lo,hi,v) result(rgb)
       real(c_float), intent(in) :: lut(:,:)
       real*8, intent(in) :: lo, hi, v
       real(c_float) :: rgb(3)
     end function colormap_rgb
     module subroutine update_styles(r)
       class(representation), intent(inout) :: r
     end subroutine update_styles
     module subroutine add_draw_elements(r,disp,obj,doanim,iqpt,ifreq,noghost,ratoms,riso,fullcell,novacwrap)
       class(representation), intent(inout) :: r
       type(scene_display), intent(in) :: disp
       type(scene_objects), intent(inout) :: obj
       logical, intent(in) :: doanim
       integer, intent(in) :: iqpt, ifreq
       logical, intent(in), optional :: noghost
       type(representation), intent(in), optional :: ratoms
       type(representation), intent(in), optional :: riso
       logical, intent(in), optional :: fullcell
       logical, intent(in), optional :: novacwrap
     end subroutine add_draw_elements
     module subroutine add_guest_elements(r,ihost,disph,obj)
       class(representation), intent(inout) :: r
       integer, intent(in) :: ihost
       type(scene_display), intent(in) :: disph
       type(scene_objects), intent(inout) :: obj
     end subroutine add_guest_elements
     module function representation_guest_ok(r) result(ok)
       class(representation), intent(in) :: r
       logical :: ok
     end function representation_guest_ok
     module subroutine representation_guest_set_system(r,isys)
       class(representation), intent(inout) :: r
       integer, intent(in) :: isys
     end subroutine representation_guest_set_system
     module subroutine representation_surface_set_region(r,ireg)
       class(representation), intent(inout) :: r
       integer, intent(in) :: ireg
     end subroutine representation_surface_set_region
     module function representation_surface_value_range(r,vmin,vmax) result(ok)
       class(representation), intent(inout) :: r
       real*8, intent(out) :: vmin, vmax
       logical :: ok
     end function representation_surface_value_range
     module function atprop_region_rgb(isys,ireg) result(rgb)
       integer, intent(in) :: isys, ireg
       real(c_float) :: rgb(3)
     end function atprop_region_rgb
     module function representation_guest_paired(r,ihost) result(ok)
       class(representation), intent(in) :: r
       integer, intent(in) :: ihost
       logical :: ok
     end function representation_guest_paired
     module function quant_chem(nti) result(j)
       integer, intent(in) :: nti
       integer :: j
     end function quant_chem
     module subroutine quant_eval(isexpr,expr,ifield,nti,id,qexpr,ntik)
       logical, intent(in) :: isexpr
       character(len=*), intent(in) :: expr
       integer, intent(in) :: ifield, nti
       integer, intent(out) :: id, ntik
       character(len=:), allocatable, intent(out) :: qexpr
     end subroutine quant_eval
     module function quant_label(isexpr,expr,ifield,nti) result(str)
       logical, intent(in) :: isexpr
       character(len=*), intent(in) :: expr
       integer, intent(in) :: ifield, nti
       character(len=:), allocatable :: str
     end function quant_label
     module subroutine quant_key(isys,isexpr,fref,nti,key)
       integer, intent(in) :: isys
       logical, intent(in) :: isexpr
       type(field_ref), intent(in) :: fref
       integer, intent(in) :: nti
       integer*8, allocatable, intent(inout) :: key(:)
     end subroutine quant_key
     module function quant_ready(isexpr,expr,exprerr) result(ok)
       logical, intent(in) :: isexpr
       character(len=*), intent(in) :: expr, exprerr
       logical :: ok
     end function quant_ready
     module subroutine plane_def_set_defaults(d,isys)
       class(plane_def), intent(inout) :: d
       integer, intent(in) :: isys
     end subroutine plane_def_set_defaults
     module subroutine plane_def_autopoints(d,isys)
       class(plane_def), intent(inout) :: d
       integer, intent(in) :: isys
     end subroutine plane_def_autopoints
     module subroutine plane_def_corners(d,isys,a0,x1,x2,e1,e2,en,errmsg)
       class(plane_def), intent(in) :: d
       integer, intent(in) :: isys
       real*8, intent(out) :: a0(3), x1(3), x2(3), e1(3), e2(3), en(3)
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine plane_def_corners
     module subroutine plane_def_grid(d,isys,x0,uu,vv,a0,e1,e2,errmsg)
       class(plane_def), intent(in) :: d
       integer, intent(in) :: isys
       real*8, intent(out) :: x0(3), uu(3), vv(3), a0(3), e1(3), e2(3)
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine plane_def_grid
     module subroutine plane_def_key(d,isys,key)
       class(plane_def), intent(in) :: d
       integer, intent(in) :: isys
       integer*8, allocatable, intent(inout) :: key(:)
     end subroutine plane_def_key
     module subroutine plane_def_values(d,isys,x0,uu,vv,ff,errmsg,npts)
       class(plane_def), intent(inout) :: d
       integer, intent(in) :: isys
       real*8, intent(in) :: x0(3), uu(3), vv(3)
       real*8, allocatable, intent(inout) :: ff(:,:)
       character(len=:), allocatable, intent(inout) :: errmsg
       integer, intent(in), optional :: npts
     end subroutine plane_def_values
     module subroutine plane_def_levels(d,ff,niso,ziso)
       class(plane_def), intent(in) :: d
       real*8, intent(in) :: ff(:,:)
       integer, intent(out) :: niso
       real*8, allocatable, intent(inout) :: ziso(:)
     end subroutine plane_def_levels
     module subroutine plane_def_contours(d,ff,uu,vv,niso,ziso,nline,lptr,xy,liso)
       class(plane_def), intent(in) :: d
       real*8, intent(in) :: ff(:,:), uu(3), vv(3)
       integer, intent(out) :: niso, nline
       real*8, allocatable, intent(inout) :: ziso(:), xy(:,:)
       integer, allocatable, intent(inout) :: lptr(:), liso(:)
     end subroutine plane_def_contours
     module subroutine plane_def_contkey(d,key)
       class(plane_def), intent(in) :: d
       integer*8, allocatable, intent(inout) :: key(:)
     end subroutine plane_def_contkey
     module subroutine plane_def_colors(d,ff,gmin,gmax,rgb)
       class(plane_def), intent(in) :: d
       real*8, intent(in) :: ff(:,:)
       real*8, intent(out) :: gmin, gmax
       real(c_float), allocatable, intent(inout) :: rgb(:,:)
     end subroutine plane_def_colors
     module subroutine plane_def_colorkey(d,key)
       class(plane_def), intent(in) :: d
       integer*8, allocatable, intent(inout) :: key(:)
     end subroutine plane_def_colorkey
     module function plane_def_cvalue(d,f)
       class(plane_def), intent(in) :: d
       real*8, intent(in) :: f
       real*8 :: plane_def_cvalue
     end function plane_def_cvalue
     module subroutine slice_update_cache(r)
       class(representation), intent(inout) :: r
     end subroutine slice_update_cache
     module subroutine slice_draw(r,obj)
       class(representation), intent(inout) :: r
       type(scene_objects), intent(inout) :: obj
     end subroutine slice_draw
     module function atoms_hascolors(r) result(ok)
       type(representation), intent(in) :: r
       logical :: ok
     end function atoms_hascolors
     module function colorbar_rep(cb,rep,nrep) result(irep)
       type(rep_colorbar), intent(in) :: cb
       type(representation), intent(in) :: rep(:)
       integer, intent(in) :: nrep
       integer :: irep
     end function colorbar_rep
     module function colorbar_source(r) result(ok)
       type(representation), intent(in) :: r
       logical :: ok
     end function colorbar_source
     module function colorbar_candidate(r) result(ok)
       type(representation), intent(in) :: r
       logical :: ok
     end function colorbar_candidate
     module function colorbar_hascolors(cb,r) result(ok)
       type(rep_colorbar), intent(in) :: cb
       type(representation), intent(in) :: r
       logical :: ok
     end function colorbar_hascolors
     module function colorbar_slot(cb,riso) result(islot)
       type(rep_colorbar), intent(in) :: cb
       type(representation), intent(in) :: riso
       integer :: islot
     end function colorbar_slot
     module function rep_slot_of(rep,nrep,uid) result(islot)
       type(representation), intent(in) :: rep(:)
       integer, intent(in) :: nrep
       integer*8, intent(in) :: uid
       integer :: islot
     end function rep_slot_of
     module function iso_slot_index(iso,uid) result(islot)
       type(rep_isosurface), intent(in) :: iso
       integer*8, intent(in) :: uid
       integer :: islot
     end function iso_slot_index
     module subroutine reset_all_styles(r,itype)
       class(representation), intent(inout) :: r
       integer, intent(in) :: itype
     end subroutine reset_all_styles
     ! atom_geom_style
     module subroutine atom_style_reset(d,r)
       class(atom_geom_style), intent(inout) :: d
       type(representation), intent(in) :: r
     end subroutine atom_style_reset
     module subroutine atom_style_reset_colors(d,r)
       class(atom_geom_style), intent(inout) :: d
       type(representation), intent(in) :: r
     end subroutine atom_style_reset_colors
     module subroutine atom_style_end(d)
       class(atom_geom_style), intent(inout) :: d
     end subroutine atom_style_end
     module subroutine atom_style_rows_for(d,isys,iat,irow)
       class(atom_geom_style), intent(inout) :: d
       integer, intent(in) :: isys
       integer, intent(in) :: iat(:)
       integer, allocatable, intent(inout) :: irow(:)
     end subroutine atom_style_rows_for
     module subroutine atom_style_split_celatoms(d,isys)
       class(atom_geom_style), intent(inout) :: d
       integer, intent(in) :: isys
     end subroutine atom_style_split_celatoms
     ! mol_geom_style
     module subroutine mol_style_reset(d,r)
       class(mol_geom_style), intent(inout) :: d
       type(representation), intent(in) :: r
     end subroutine mol_style_reset
     module subroutine mol_style_end(d)
       class(mol_geom_style), intent(inout) :: d
     end subroutine mol_style_end
     ! bond_geom_style
     module subroutine generate_neighstars(d,r)
       class(bond_geom_style), intent(inout) :: d
       type(representation), intent(in) :: r
     end subroutine generate_neighstars
     module subroutine copy_neighstars_from_system(d,isys)
       class(bond_geom_style), intent(inout) :: d
       integer, intent(in) :: isys
     end subroutine copy_neighstars_from_system
     module subroutine bond_style_refresh_nstar(d,r)
       class(bond_geom_style), intent(inout) :: d
       type(representation), intent(in) :: r
     end subroutine bond_style_refresh_nstar
     module subroutine bond_style_reset(d,r)
       class(bond_geom_style), intent(inout) :: d
       type(representation), intent(in) :: r
     end subroutine bond_style_reset
     module subroutine bond_style_end(d)
       class(bond_geom_style), intent(inout) :: d
     end subroutine bond_style_end
     ! label_geom_style
     module subroutine label_style_reset(d,r)
       class(label_geom_style), intent(inout) :: d
       type(representation), intent(in) :: r
     end subroutine label_style_reset
     module subroutine label_style_atprop_text(d,r)
       class(label_geom_style), intent(inout) :: d
       type(representation), intent(in) :: r
     end subroutine label_style_atprop_text
     module subroutine label_style_reset_cps(d,r)
       class(label_geom_style), intent(inout) :: d
       type(representation), intent(in) :: r
     end subroutine label_style_reset_cps
     module subroutine gpaths_reset_paths(g,isys)
       class(rep_gpaths), intent(inout) :: g
       integer, intent(in) :: isys
     end subroutine gpaths_reset_paths
     module function gpaths_paths_ok(g,isys) result(ok)
       class(rep_gpaths), intent(in) :: g
       integer, intent(in) :: isys
       logical :: ok
     end function gpaths_paths_ok
     module subroutine gpaths_apply_style(g,color,radius)
       class(rep_gpaths), intent(inout) :: g
       logical, intent(in) :: color, radius
     end subroutine gpaths_apply_style
     module subroutine gpaths_fill_rgb(g)
       class(rep_gpaths), intent(inout) :: g
     end subroutine gpaths_fill_rgb
     module subroutine gpaths_add_trace(g,t)
       class(rep_gpaths), intent(inout) :: g
       type(gpaths_trace), intent(inout) :: t
     end subroutine gpaths_add_trace
     module subroutine gpaths_remove_trace(g,it)
       class(rep_gpaths), intent(inout) :: g
       integer, intent(in) :: it
     end subroutine gpaths_remove_trace
     module subroutine gpaths_drop_traces(g)
       class(rep_gpaths), intent(inout) :: g
     end subroutine gpaths_drop_traces
     module subroutine gpaths_trace_make_seeds(t,isys,ifield,x,typ,seeds,errmsg)
       use flux, only: flux_seed
       class(gpaths_trace), intent(in) :: t
       integer, intent(in) :: isys, ifield
       real*8, intent(in) :: x(3)
       integer, intent(in) :: typ
       type(flux_seed), allocatable, intent(inout) :: seeds(:)
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine gpaths_trace_make_seeds
     module subroutine gpaths_trace_fill_copies(t)
       class(gpaths_trace), intent(inout) :: t
     end subroutine gpaths_trace_fill_copies
     module subroutine gpaths_run_trace(g,isys,t,errmsg,abortable)
       class(rep_gpaths), intent(inout) :: g
       integer, intent(in) :: isys
       type(gpaths_trace), intent(inout) :: t
       character(len=:), allocatable, intent(out) :: errmsg
       logical, intent(in), optional :: abortable
     end subroutine gpaths_run_trace
     module subroutine gpaths_cache_take(g,cache)
       class(rep_gpaths), intent(inout) :: g
       type(gpaths_cache), intent(inout) :: cache
     end subroutine gpaths_cache_take
     module subroutine gpaths_cache_put(g,cache)
       class(rep_gpaths), intent(inout) :: g
       type(gpaths_cache), intent(inout) :: cache
     end subroutine gpaths_cache_put
     module function gpaths_traces_stale(g,isys) result(stale)
       class(rep_gpaths), intent(in) :: g
       integer, intent(in) :: isys
       logical :: stale
     end function gpaths_traces_stale
     module subroutine gpaths_path_end(g,isys,icp,j,iat,lvec)
       class(rep_gpaths), intent(in) :: g
       integer, intent(in) :: isys, icp, j
       integer, intent(out) :: iat
       integer, intent(out) :: lvec(3)
     end subroutine gpaths_path_end
     module subroutine label_style_end(d)
       class(label_geom_style), intent(inout) :: d
     end subroutine label_style_end
     module subroutine coordpoly_style_rows_for(d,isys,iat,irow)
       class(coordpoly_geom_style), intent(inout) :: d
       integer, intent(in) :: isys
       integer, intent(in) :: iat(:)
       integer, allocatable, intent(inout) :: irow(:)
     end subroutine coordpoly_style_rows_for
     module subroutine coordpoly_style_alloc(d,ntype,nspc)
       class(coordpoly_geom_style), intent(inout) :: d
       integer, intent(in) :: ntype
       integer, intent(in) :: nspc
     end subroutine coordpoly_style_alloc
     module subroutine coordpoly_style_reset(d,r)
       class(coordpoly_geom_style), intent(inout) :: d
       type(representation), intent(in) :: r
     end subroutine coordpoly_style_reset
     module subroutine coordpoly_style_end(d)
       class(coordpoly_geom_style), intent(inout) :: d
     end subroutine coordpoly_style_end
     module subroutine coordpoly_classify_species(isys,spccenter,spccorner)
       integer, intent(in) :: isys
       logical, allocatable, intent(inout) :: spccenter(:)
       logical, allocatable, intent(inout) :: spccorner(:)
     end subroutine coordpoly_classify_species
     module subroutine symelem_style_reset(d,r)
       class(symelem_style), intent(inout) :: d
       type(representation), intent(in) :: r
     end subroutine symelem_style_reset
     module subroutine symelem_style_end(d)
       class(symelem_style), intent(inout) :: d
     end subroutine symelem_style_end
  end interface

end module representations
