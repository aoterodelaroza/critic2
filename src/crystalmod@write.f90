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

! Routines for reporting or exporting crystal/molecular structures
submodule (crystalmod) write
  implicit none

  !xx! private procedures

contains

  !> Name of an n-mer of order isize ("dimer", "trimer", ...).
  module function nmer_name(isize) result(nm)
    use tools_io, only: string
    integer, intent(in) :: isize
    character(len=:), allocatable :: nm

    select case (isize)
    case (1)
       nm = "monomer"
    case (2)
       nm = "dimer"
    case (3)
       nm = "trimer"
    case (4)
       nm = "tetramer"
    case (5)
       nm = "pentamer"
    case (6)
       nm = "hexamer"
    case (7)
       nm = "heptamer"
    case (8)
       nm = "octaamer"
    case (9)
       nm = "nonamer"
    case default
       nm = string(isize) // "-mer"
    end select

  end function nmer_name

  !> Write information about the crystal structure to the output. lcrys =
  !> information about the structure. lq = list of atomic species.
  module subroutine struct_report(c,lcrys,lq)
    use global, only: iunitname0, dunit0, iunit
    use tools_math, only: cellpar_from_metric
    use tools_io, only: uout, string, ioj_center, ioj_left, ioj_right
    use param, only: bohrtoa, maxzat, atmass, pcamu, bohrtocm
    class(crystal), intent(inout) :: c
    logical, intent(in) :: lcrys
    logical, intent(in) :: lq

    integer :: i, j, k, iz, is
    real*8 :: nelec
    real*8 :: xcm(3), x0(3), xlen(3), xang(3), xred(3,3)
    real*8 :: dens, mass, rnn2
    character(len=:), allocatable :: str1
    real*8, allocatable :: nis(:)
    real*8 :: zp

    character*1, parameter :: lvecname(3) = (/"a","b","c"/)

    if (lcrys) then
       ! Header
       if (.not.c%ismolecule) then
          write (uout,'("* Crystal structure")')
          if (len_trim(c%origin_label()) > 0) &
             write (uout,'("  From: ",A)') c%origin_label()
          write (uout,'("  Lattice parameters (bohr): ",3(A,"  "))') &
             string(c%aa(1),'f',decimal=6), string(c%aa(2),'f',decimal=6), string(c%aa(3),'f',decimal=6)
          write (uout,'("  Lattice parameters (ang): ",3(A,"  "))') &
             string(c%aa(1)*bohrtoa,'f',decimal=6), string(c%aa(2)*bohrtoa,'f',decimal=6), string(c%aa(3)*bohrtoa,'f',decimal=6)
          write (uout,'("  Lattice angles (degrees): ",3(A,"  "))') &
             string(c%bb(1),'f',decimal=3), string(c%bb(2),'f',decimal=3), string(c%bb(3),'f',decimal=3)
       else
          write (uout,'("* Molecular structure")')
          if (len_trim(c%origin_label()) > 0) &
             write (uout,'("  From: ",A)') c%origin_label()
          write (uout,'("  Encompassing cell dimensions (bohr): ",3(A,"  "))') &
             string(c%aa(1),'f',decimal=6), string(c%aa(2),'f',decimal=6), string(c%aa(3),'f',decimal=6)
          write (uout,'("  Encompassing cell dimensions (ang): ",3(A,"  "))') &
             string(c%aa(1)*bohrtoa,'f',decimal=6), string(c%aa(2)*bohrtoa,'f',decimal=6), string(c%aa(3)*bohrtoa,'f',decimal=6)
       endif

       ! empirical formula (weighted by site occupancy)
       write (uout,'("  Empirical formula: ",A)') c%formula_string(.true.)
       if (.not.c%ismolecule) then
          write (uout,'("  Number of non-equivalent atoms in the unit cell: ",A)') string(c%nneq)
          write (uout,'("  Number of atoms in the unit cell: ",A)') string(c%ncel)
       else
          write (uout,'("  Number of atoms: ",A)') string(c%ncel)
       endif
       write (uout,'("  Number of atomic species: ",A)') string(c%nspc)
       call c%composition(nis)
       nelec = 0d0
       mass = 0d0
       do is = 1, c%nspc
          iz = c%spc(is)%z
          if (iz >= maxzat .or. iz <= 0) cycle
          nelec = nelec + iz * nis(is)
          mass = mass + atmass(iz) * nis(is)
       end do
       if (abs(nelec - anint(nelec)) < 1d-6) then
          write (uout,'("  Number of electrons (with zero atomic charge): ",A)') string(nint(nelec))
       else
          write (uout,'("  Number of electrons (with zero atomic charge): ",A)') string(nelec,'f',decimal=4)
       end if
       if (.not.c%ismolecule) then
          write (uout,'("  Molar mass (amu, per unit cell): ",A)') string(mass,'f',decimal=3)
       else
          write (uout,'("  Molar mass (amu): ",A)') string(mass,'f',decimal=3)
       end if

       ! Cell volume and density, space group short report
       if (.not.c%ismolecule) then
          dens = (mass*pcamu) / (c%omega*bohrtocm**3)
          write (uout,'("  Cell volume (bohr^3): ",A)') string(c%omega,'f',decimal=5)
          write (uout,'("  Cell volume (ang^3): ",A)') string(c%omega * bohrtoa**3,'f',decimal=5)
          write (uout,'("  Density (g/cm^3): ",A)') string(dens,'f',decimal=5)
          ! space group, very short report
          if (c%havesym > 0 .and. c%spgavail) then
             write(uout,'("  Space group (H-M): ",A, " (",A,")")') &
                string(c%spg%international_symbol), string(c%spg%spacegroup_number)
          else
             write(uout,'("  Space group (H-M): ---")')
          end if
       end if

       write (uout,*)
    end if

    if (lq) then
       write (uout,'("+ List of atomic species: ")')
       write (uout,'("# spc = atomic species. Z = atomic number. name = atomic name (symbol).")')
       write (uout,'("# ",99(A," "))') string("spc",3,ioj_center), &
          string("Z",3,ioj_center), string("name",7,ioj_center)
       do i = 1, c%nspc
          write (uout,'("  ",99(A," "))') string(i,3,ioj_center), &
             string(c%spc(i)%z,3,ioj_center), string(c%spc(i)%name,7,ioj_center)
       end do
       write (uout,*)
    end if

    if (lcrys) then
       ! List of atoms in crystallographic coordinates
       if (.not.c%ismolecule) then
          write (uout,'("+ List of non-equivalent atoms in the unit cell (cryst. coords.): ")')
          write (uout,'("# at = complete list atomic ID. xyz = Cartesian coordinates. spc = atomic species.")')
          write (uout,'("# wyck = wyckoff position. name = atomic name (symbol). mult = multiplicity.")')
          write (uout,'("# Z = atomic number.")')
          ! the occupancy column is shown only for structures with partial
          ! occupancies; a mixed site lists the occupants instead of a number
          if (c%haveocc) &
             write (uout,'("# occ = site occupancy (mixed sites: the species and occupancy of each occupant).")')

          if (c%haveocc) then
             str1 = string("occ",8,ioj_center)
          else
             str1 = ""
          end if
          write (uout,'("# ",99(A," "))') string("nat",3,ioj_center), &
             string("x",14,ioj_center), string("y",14,ioj_center),&
             string("z",14,ioj_center), string("spc",3,ioj_center), string("wyck",4,ioj_center), &
             string("name",7,ioj_center), string("mult",4,ioj_center), string("Z",3,ioj_center), str1
          do i=1, c%nneq
             is = c%at(i)%is
             ! occupancy column: the occupant list for a mixed site, a single
             ! number for a single (partial or full) occupancy, empty otherwise
             if (.not.c%haveocc) then
                str1 = ""
             elseif (c%at(i)%mix%nocc >= 2) then
                str1 = c%mix_string(i)
             else
                str1 = string(c%at(i)%occ,'f',length=8,decimal=4,justify=3)
             end if
             write (uout,'("  ",99(A," "))') string(i,3,ioj_center),&
                (string(c%at(i)%x(j),'f',length=14,decimal=10,justify=3),j=1,3),&
                string(is,3,ioj_center), string(c%at(i)%mult,3,ioj_right) // c%at(i)%wyc, &
                string(c%at(i)%name,7,ioj_center), &
                string(c%at(i)%mult,4,ioj_center), string(c%spc(is)%z,3,ioj_center), str1
          enddo
          write (uout,*)

          write (uout,'("+ List of atoms in the unit cell (cryst. coords.): ")')
          write (uout,'("# at = complete list atomic ID. xyz = Cartesian coordinates. spc = atomic species.")')
          write (uout,'("# name = atomic name (symbol). Z = atomic number. nat = non-equivalent atom id.")')
          if (allocated(c%mol) .and. c%nmol > 0) then
             write (uout,'("# mol = molecular fragment.")')
             str1 = string("mol",3,ioj_center)
          else
             str1 = ""
          end if
          write (uout,'("# ",99(A," "))') string("at",3,ioj_center),&
             string("x",14,ioj_center), string("y",14,ioj_center),&
             string("z",14,ioj_center), string("spc",3,ioj_center), string("name",7,ioj_center),&
             string("Z",3,ioj_center), string("nat",3,ioj_center), str1
          do i=1,c%ncel
             is = c%atcel(i)%is
             if (allocated(c%mol) .and. c%nmol > 0) then
                str1 = string(c%idatcelmol(1,i),3,ioj_center)
             else
                str1 = ""
             end if
             write (uout,'("  ",99(A," "))') &
                string(i,3,ioj_center),&
                string(c%atcel(i)%x(1),'f',length=14,decimal=10,justify=3),&
                string(c%atcel(i)%x(2),'f',length=14,decimal=10,justify=3),&
                string(c%atcel(i)%x(3),'f',length=14,decimal=10,justify=3),&
                string(is,3,ioj_center),&
                string(c%at(c%atcel(i)%idx)%name,7,ioj_center),&
                string(c%spc(is)%z,3,ioj_center),&
                string(c%atcel(i)%idx,3,ioj_center), str1
          enddo
          write (uout,*)

          write (uout,'("+ Lattice vectors (",A,")")') iunitname0(iunit)
          do i = 1, 3
             write (uout,'("    ",A,": ",3(A," "))') lvecname(i),&
                (string(c%m_x2c(j,i)*dunit0(iunit),'f',length=16,decimal=10,justify=5),j=1,3)
          end do
          write (uout,*)
       end if

       ! List of atoms in Cartesian coordinates
       write (uout,'("+ List of atoms in Cartesian coordinates (",A,"): ")') iunitname0(iunit)
       write (uout,'("# at = complete list atomic ID. xyz = Cartesian coordinates. spc = atomic species.")')
       write (uout,'("# name = atomic name (symbol). Z = atomic number. dnn = nearest-neighbor distance.")')
       if (allocated(c%mol) .and. c%nmol > 0) then
          write (uout,'("# nat = non-equivalent atom id. mol = molecular fragment.")')
          str1 = string("mol",3,ioj_center)
       else
          write (uout,'("# nat = non-equivalent atom id. ")')
          str1 = ""
       end if
       write (uout,'("# ",99(A," "))') string("at",3,ioj_center), &
          string("x",16,ioj_center), string("y",16,ioj_center),&
          string("z",16,ioj_center), string("spc",3,ioj_center), string("name",7,ioj_center),&
          string("Z",3,ioj_center), string("dnn",10,ioj_center), string("nat",3,ioj_center), str1
       do i=1,c%ncel
          is = c%atcel(i)%is
          if (allocated(c%mol) .and. c%nmol > 0) then
             str1 = string(c%idatcelmol(1,i),3,ioj_center)
          else
             str1 = ""
          end if
          rnn2 = c%get_rnn2(c%atcel(i)%idx)
          write (uout,'("  ",99(A," "))') &
             string(i,3,ioj_center),&
             (string((c%atcel(i)%r(j)+c%molx0(j))*dunit0(iunit),'f',length=16,decimal=10,justify=5),j=1,3),&
             string(is,3,ioj_center),string(c%at(c%atcel(i)%idx)%name,7,ioj_center), string(c%spc(is)%z,3,ioj_center),&
             string(2d0*rnn2*dunit0(iunit),'f',length=10,decimal=4,justify=4), &
             string(c%atcel(i)%idx,3,ioj_center), str1
       enddo
       write (uout,*)

       ! Encompassing region for the molecule
       if (c%ismolecule) then
          write (uout,'("+ Limits of the molecular cell (in fractions of the unit cell).")')
          write (uout,'("# The part of the unit cell outside the molecular cell represents")')
          write (uout,'("# infinity (no CPs or gradient paths in it).")')
          write (uout,'("  x-axis: ",A," -> ",A)') trim(string(c%molborder(1),'f',10,4)), trim(string(1d0-c%molborder(1),'f',10,4))
          write (uout,'("  y-axis: ",A," -> ",A)') trim(string(c%molborder(2),'f',10,4)), trim(string(1d0-c%molborder(2),'f',10,4))
          write (uout,'("  z-axis: ",A," -> ",A)') trim(string(c%molborder(3),'f',10,4)), trim(string(1d0-c%molborder(3),'f',10,4))
          write (uout,*)
       end if

       ! Write symmetry operations
       if (c%ismolecule) then
          !! molecules !!
          if (c%pg%avail) call c%pg%report()
       else
          !! crystals !!
          write(uout,'("+ List of symmetry operations (",A,"):")') string(c%neqv)
          do k = 1, c%neqv
             write (uout,'("  Operation ",A,":")') string(k)
             write (uout,'(2("    ",4(A," ")/),"    ",4(A," "))') &
                ((string(c%rotm(i,j,k),'f',length=9,decimal=6,justify=3), j = 1, 4), i = 1, 3)
          enddo
          write (uout,*)

          call c%struct_report_symxyz()

          write(uout,'("+ List of centering vectors (",A,"):")') string(c%ncv)
          do k = 1, c%ncv
             write (uout,'("  Vector ",A,": ",3(A," "))') string(k), &
                (string(c%cen(i,k),'f',length=9,decimal=6), i = 1, 3)
          enddo
          write (uout,*)

          call c%struct_report_symmetry()

          write (uout,'("+ Cartesian/crystallographic coordinate transformation matrices:")')
          write (uout,'("  A = car to crys (xcrys = A * xcar, ",A,"^-1)")') iunitname0(iunit)
          do i = 1, 3
             write (uout,'("    ",3(A," "))') (string(c%m_c2x(i,j)/dunit0(iunit),'f',length=16,decimal=10,justify=5),j=1,3)
          end do
          write (uout,'("  B = crys to car (xcar = B * xcrys, ",A,")")') iunitname0(iunit)
          do i = 1, 3
             write (uout,'("    ",3(A," "))') (string(c%m_x2c(i,j)*dunit0(iunit),'f',length=16,decimal=10,justify=5),j=1,3)
          end do
          write (uout,'("  G = metric tensor (B''*B, ",A,"^2)")') iunitname0(iunit)
          do i = 1, 3
             write (uout,'("    ",3(A," "))') (string(c%gtensor(i,j)*dunit0(iunit)**2,'f',length=16,decimal=10,justify=5),j=1,3)
          end do
          write (uout,*)
       end if

       ! Discrete molecules, if available
       if (allocated(c%nstar) .and. allocated(c%mol) .and. c%nmol > 0) then
          write (uout,'("+ List of fragments in the system (",A,")")') string(c%nmol)
          write (uout,'("# Id = fragment ID. nat = number of atoms in fragment. C-o-m = center of mass (",A,").")')&
             iunitname0(iunit)
          write (uout,'("# Discrete = is this fragment finite?")')

          if (.not.c%ismolecule.and.c%ismol3d.and.allocated(c%idxmol)) then
             ! the table with the molecular equivalence integers
             write (uout,'("# idx = 0 (molecule is symmetry-unique), n>0 (equivalent to molecule n)")')
             write (uout,'("# Id  nat           Center of mass            Discrete idx")')
             do i = 1, c%nmol
                if (c%ismolecule) then
                   xcm = (c%mol(i)%cmass()+c%molx0) * dunit0(iunit)
                else
                   xcm = c%c2x(c%mol(i)%cmass())
                end if
                write (uout,'(99("  ",A))') string(i,3,ioj_left), string(c%mol(i)%nat,4,ioj_left),&
                   (string(xcm(j),'f',10,6,3),j=1,3), string(c%mol(i)%discrete), string(c%idxmol(i),3,ioj_right)
             end do
          else
             ! the simple table with just the list of fragments
             write (uout,'("# Id  nat           Center of mass            Discrete")')
             do i = 1, c%nmol
                if (c%ismolecule) then
                   xcm = (c%mol(i)%cmass()+c%molx0) * dunit0(iunit)
                else
                   xcm = c%c2x(c%mol(i)%cmass())
                end if
                write (uout,'(99("  ",A))') string(i,3,ioj_left), string(c%mol(i)%nat,4,ioj_left),&
                   (string(xcm(j),'f',10,6,3),j=1,3), string(c%mol(i)%discrete)
             end do
          end if

          if (.not.c%ismolecule) then
             if (c%ismol3d .or. c%nlvac == 3) then
                write (uout,'(/"+ This is a molecular crystal.")')
                write (uout,'("  Number of molecules per cell (Z) = ",A)') string(c%nmol)

                ! Z' = Z / multiplicity of the general position
                zp = real(c%nmol,8) / real(c%neqv,8)
                if (abs(zp - nint(zp)) < 1d-5) then
                   write (uout,'("  Number of molecules in the asymmetric unit (Z'') = ",A)') string(nint(zp))
                else
                   write (uout,'("  Number of molecules in the asymmetric unit (Z'') = ",A)') string(zp,'f',decimal=2)
                end if

             else if (c%nlvac == 2) then
                write (uout,'(/"+ This is a 1D periodic (polymer) structure.")')
                write (uout,'("  Vacuum lattice vectors: (",2(A," "),A,"), (",2(A," "),A,")")') &
                   (string(c%lvac(j,1)),j=1,3), (string(c%lvac(j,2)),j=1,3)
                write (uout,'("  Connected lattice vectors: (",2(A," "),A,")")') &
                   (string(c%lcon(j,1)),j=1,3)
             else if (c%nlvac == 1) then
                write (uout,'(/"+ This is a 2D periodic (layered) structure.")')
                write (uout,'("  Vacuum lattice vectors: (",2(A," "),A,")")') &
                   (string(c%lvac(j,1)),j=1,3)
                write (uout,'("  Connected lattice vectors: (",2(A," "),A,"), (",2(A," "),A,")")') &
                   (string(c%lcon(j,1)),j=1,3), (string(c%lcon(j,2)),j=1,3)
             else
                write (uout,'(/"+ This is a 3D periodic structure.")')
             end if
          end if
          write (uout,*)
       end if

       ! Wigner-Seitz cell
       if (.not.c%ismolecule) then
          write (uout,'("+ Vertex of the WS cell in cryst. coords. (",A,")")') string(c%ws_nv)
          write (uout,'("# id = vertex ID. xyz = vertex cryst. coords. d = vertex distance to origin (",A,").")') iunitname0(iunit)
          write (uout,'(5("  ",A))') string("id",length=3,justify=ioj_right),&
             string("x",length=11,justify=ioj_center),&
             string("y",length=11,justify=ioj_center),&
             string("z",length=11,justify=ioj_center),&
             string("d ("//iunitname0(iunit)//")",length=14,justify=ioj_center)
          do i = 1, c%ws_nv
             x0 = c%x2c(c%ws_x(:,i))
             write (uout,'(5("  ",A))') string(i,length=3,justify=ioj_right), &
                (string(c%ws_x(j,i),'f',length=11,decimal=6,justify=4),j=1,3), &
                string(norm2(x0)*dunit0(iunit),'f',length=14,decimal=8,justify=4)
          enddo
          write (uout,*)

          write (uout,'("+ Faces of the WS cell (",A,")")') string(c%ws_nf)
          write (uout,'("# Face ID: vertexID1 vertexID2 ...")')
          do i = 1, c%ws_nf
             write (uout,'("  ",A,": ",999(A," "))') string(i,length=2,justify=ioj_right), &
                (string(c%ws_iside(j,i),length=2),j=1,c%ws_nside(i))
          end do
          write (uout,*)

          write (uout,'("+ Lattice vectors for the Wigner-Seitz neighbors")')
          write (uout,'("# FaceID: Voronoi lattice vector (cryst. coords.)")')
          do i = 1, c%ws_nf
             write (uout,'("  ",A,": ",99(A," "))') string(i,length=2,justify=ioj_right), &
                (string(c%ws_ineighx(j,i),length=2,justify=ioj_right),j=1,3)
          end do
          write (uout,*)

          write (uout,'("+ Lattice vectors for the Delaunay reduced cell (cryst. coords.)")')
          do i = 1, 3
             write (uout,'("  ",A,": ",99(A," "))') lvecname(i), &
                (string(nint(c%m_xr2x(j,i)),length=2,justify=ioj_right),j=1,3)
          end do

          do i = 1, 3
             x0 = c%m_xr2x(:,i)
             xred(:,i) = c%x2c(x0)
          end do
          call cellpar_from_metric(matmul(transpose(xred),xred),xlen,xang)

          write (uout,'("  Delaunay reduced cell lengths: ",99(A," "))') &
             (string(xlen(j),'f',decimal=6,justify=ioj_right),j=1,3)
          write (uout,'("  Delaunay reduced cell angles: ",99(A," "))') &
             (string(xang(j),'f',decimal=3,justify=ioj_right),j=1,3)
          write (uout,*)

          write (uout,'("+ Is the cell orthogonal? ",L1)') c%isortho
          write (uout,'("+ Is the reduced cell orthogonal? ",L1/)') c%isortho_del
       end if
    end if

  end subroutine struct_report

  !> Return the occupant list of a mixed/substitutional non-equivalent
  !> site i or an empty string if i is not mixed. decimal (default 2)
  !> sets the number of occupancy decimals.
  module function mix_string(c,i,decimal) result(str)
    use tools_io, only: string
    class(crystal), intent(in) :: c
    integer, intent(in) :: i
    integer, intent(in), optional :: decimal
    character(len=:), allocatable :: str

    integer :: k, dec

    str = ""
    if (.not.allocated(c%at(i)%mix)) return
    if (c%at(i)%mix%nocc < 2) return
    dec = 2
    if (present(decimal)) dec = decimal
    do k = 1, c%at(i)%mix%nocc
       str = str // trim(c%spc(c%at(i)%mix%is(k))%name) // "(" //&
          string(c%at(i)%mix%occ(k),'f',decimal=dec) // ")"
       if (k < c%at(i)%mix%nocc) str = str // "/"
    end do

  end function mix_string

  !> Occupancy-weighted number of atoms per species in the unit cell.
  !> On output nis(1:nspc) holds, for each species, the sum over the cell
  !> atoms of their occupancy.
  module subroutine composition(c,nis)
    class(crystal), intent(in) :: c
    real*8, allocatable, intent(inout) :: nis(:)

    integer :: i, k

    if (allocated(nis)) deallocate(nis)
    allocate(nis(c%nspc))
    nis = 0d0
    do i = 1, c%nneq
       if (c%haveocc) then
          do k = 1, c%at(i)%mix%nocc
             nis(c%at(i)%mix%is(k)) = nis(c%at(i)%mix%is(k)) + c%at(i)%mult * c%at(i)%mix%occ(k)
          end do
       else
          nis(c%at(i)%is) = nis(c%at(i)%is) + real(c%at(i)%mult,8)
       end if
    end do

  end subroutine composition

  !> Number of formula units Z in the cell. For a crystal with partial
  !> occupancies, the greatest common divisor of the occupancy-weighted
  !> atom counts per element when they are all near-integer, and 1
  !> otherwise. For a molecular crystal, the greatest common divisor
  !> of the number of molecules of each kind (molecules with the same
  !> composition are the same kind), which is the number of molecules
  !> if they are all the same. For a molecule, 1. Otherwise the
  !> greatest common divisor of the atom counts per element, that is,
  !> the multiplicity of the empirical formula.
  module function formula_units(c) result(nz)
    use tools_math, only: gcd
    use param, only: maxzat
    class(crystal), intent(in) :: c
    integer :: nz

    integer :: i, j, k, iz, natmol, nkind
    integer :: nat(maxzat), nat1(maxzat)
    integer, allocatable :: natkind(:,:), nmolkind(:)
    real*8 :: atcf(maxzat)
    real*8, allocatable :: rnis(:)

    nz = 1
    if (c%ismolecule) return

    if (c%haveocc) then
       ! partial occupancies: occupancy-weighted counts, integer or nothing
       call c%composition(rnis)
       atcf = 0d0
       do i = 1, c%nspc
          iz = c%spc(i)%z
          if (iz > 0 .and. iz <= maxzat) atcf(iz) = atcf(iz) + rnis(i)
       end do
       if (.not.all(abs(atcf - anint(atcf)) < 1d-4)) return
       nat = nint(atcf)
    else
       ! a molecular crystal: classify the molecules by composition; Z
       ! is the greatest common divisor of the number of molecules of
       ! each kind (the number of molecules, if they are all the same)
       if (c%ismol3d .and. c%nmol > 0) then
          allocate(natkind(maxzat,c%nmol),nmolkind(c%nmol))
          nkind = 0
          natmol = 0
          do i = 1, c%nmol
             nat1 = 0
             do j = 1, c%mol(i)%nat
                iz = c%mol(i)%spc(c%mol(i)%at(j)%is)%z
                if (iz > 0 .and. iz <= maxzat) nat1(iz) = nat1(iz) + 1
             end do
             natmol = natmol + sum(nat1)
             do k = 1, nkind
                if (all(nat1 == natkind(:,k))) exit
             end do
             if (k > nkind) then
                nkind = k
                natkind(:,k) = nat1
                nmolkind(k) = 0
             end if
             nmolkind(k) = nmolkind(k) + 1
          end do
          if (natmol == c%ncel) then
             nz = gcd(nmolkind(1:nkind),nkind)
             return
          end if
       end if

       ! anything else: count the atoms of each element
       nat = 0
       do i = 1, c%ncel
          iz = c%spc(c%atcel(i)%is)%z
          if (iz > 0 .and. iz <= maxzat) nat(iz) = nat(iz) + 1
       end do
    end if

    ! the multiplicity of the empirical formula
    nz = 0
    do i = 1, maxzat
       if (nat(i) > 0) then
          if (nz == 0) then
             nz = nat(i)
          else
             nz = gcd(nz,nat(i))
          end if
       end if
    end do
    nz = max(nz,1)

  end function formula_units

  !> Return the empirical formula as a string, weighted by site occupancy.
  module function formula_string(c,useparen) result(str)
    use tools_math, only: gcd
    use tools_io, only: string
    class(crystal), intent(in) :: c
    logical, intent(in) :: useparen
    character(len=:), allocatable :: str

    integer :: i, maxdv
    real*8, allocatable :: nis(:)
    integer, allocatable :: inis(:)
    logical :: clean
    real*8 :: dv, dvany

    real*8, parameter :: eps = 1d-4

    call c%composition(nis)
    allocate(inis(c%nspc))
    inis = nint(nis)
    clean = all(abs(nis - inis) < eps)

    str = ""
    if (clean) then
       ! integer empirical formula reduced by the gcd of the counts
       maxdv = gcd(inis,c%nspc)
       if (maxdv <= 0) maxdv = 1
       do i = 1, c%nspc
          if (inis(i) == 0) cycle
          str = str // spc_count(i,string(inis(i)/maxdv))
       end do
    else
       ! fractional occupancy: normalize by the smallest (near-)integer nonzero
       ! count if there is one, else by the smallest nonzero count
       dv = -1d0
       dvany = -1d0
       do i = 1, c%nspc
          if (nis(i) < eps) cycle
          if (dvany < 0d0 .or. nis(i) < dvany) dvany = nis(i)
          if (abs(nis(i) - nint(nis(i))) < eps) then
             if (dv < 0d0 .or. nis(i) < dv) dv = nis(i)
          end if
       end do
       if (dv < 0d0) dv = dvany
       if (dv <= 0d0) dv = 1d0
       do i = 1, c%nspc
          if (nis(i) < eps) cycle
          str = str // spc_count(i,fmtcount(nis(i)/dv,.false.))
       end do
    end if

  contains
    ! format one species entry "name(cnt) " or "namecnt "
    function spc_count(i,cnt) result(s)
      integer, intent(in) :: i
      character(len=*), intent(in) :: cnt
      character(len=:), allocatable :: s
      if (useparen) then
         s = trim(c%spc(i)%name) // "(" // trim(cnt) // ") "
      else
         s = trim(c%spc(i)%name) // trim(cnt) // " "
      end if
    end function spc_count

  end function formula_string

  !> Format a real atom count as a string: an integer when it is
  !> (near-)integer, otherwise with up to 3 decimals and trailing zeros
  !> trimmed. If blank_if_one, a count of 1 returns an empty string (for
  !> chemical-formula subscripts that omit the "1").
  function fmtcount(x,blank_if_one) result(s)
    use tools_io, only: string
    real*8, intent(in) :: x
    logical, intent(in) :: blank_if_one
    character(len=:), allocatable :: s

    ! half of the 1d-3 display precision, so anything that would render as
    ! "N.000" is treated as the integer N
    real*8, parameter :: eps = 5d-4

    if (abs(x - anint(x)) < eps) then
       if (blank_if_one .and. nint(x) == 1) then
          s = ""
       else
          s = string(nint(x))
       end if
    else
       s = string(x,'f',decimal=3)
       do while (len(s) > 0 .and. s(len(s):len(s)) == "0")
          s = s(1:len(s)-1)
       end do
       if (len(s) > 0 .and. s(len(s):len(s)) == ".") s = s(1:len(s)-1)
    end if

  end function fmtcount

  !> Write information about the crystal symmetry.
  module subroutine struct_report_symmetry(c)
    use tools_io, only: string, uout
    class(crystal), intent(in) :: c

    character(len=3) :: schpg
    integer :: holo, laue

    if (.not.c%ismolecule .and. c%havesym > 0) then
       write(uout,'("+ Crystal symmetry information")')
       if (c%spgavail) then
          write(uout,'("  Space group (Hermann-Mauguin): ",A, " (number ",A,")")') &
             string(c%spg%international_symbol), string(c%spg%spacegroup_number)
          write(uout,'("  Point group (Hermann-Mauguin): ",A)') string(c%spg%pointgroup_symbol)

          call pointgroup_info(c%spg%pointgroup_symbol,schpg,holo,laue)
          write(uout,'("  Point group (Schoenflies): ",A)') string(schpg)
          write(uout,'("  Holohedry: ",A)') string(holo_string(holo))
          write(uout,'("  Laue class: ",A)') string(laue_string(laue))
       else
          write(uout,'("  -- not available --")')
       end if
       write (uout,*)
    end if

  end subroutine struct_report_symmetry

  !> Write the list of symmetry operations to stdout, using
  !> crystallographic notation (if possible). If strfin is present,
  !> return the strings in that variable instead of writing them to
  !> uout. hmsym, if present, return the Hermann-Mauguin symbol for
  !> the operations. If axcr, return the operation axes in
  !> cryst. coordinates.
  module subroutine struct_report_symxyz(c,strfin,hmsym,axcr)
    use tools_io, only: uout, string, ioj_right
    use global, only: symprec
    use param, only: mlen
    class(crystal), intent(in) :: c
    character(len=mlen), intent(out), optional :: strfin(c%neqv*c%ncv)
    character(len=mlen), intent(out), optional :: hmsym(c%neqv*c%ncv)
    real*8, intent(out), optional :: axcr(3,c%neqv*c%ncv)

    real*8, parameter :: rfrac(25) = (/-12d0/12d0,-11d0/12d0,-10d0/12d0,&
       -9d0/12d0,-8d0/12d0,-7d0/12d0,-6d0/12d0,-5d0/12d0,-4d0/12d0,-3d0/12d0,&
       -2d0/12d0,-1d0/12d0,0d0/12d0,1d0/12d0,2d0/12d0,3d0/12d0,4d0/12d0,&
       5d0/12d0,6d0/12d0,7d0/12d0,8d0/12d0,9d0/12d0,10d0/12d0,11d0/12d0,12d0/12d0/)
    character*6, parameter :: sfrac(25) = (/"      ","-11/12","-5/6  ",&
       "-3/4  ","-2/3  ","-7/12 ","-1/2  ","-5/12 ","-1/3  ","-1/4  ","-1/6  ",&
       "-1/12 ","      ","1/12  ","1/6   ","1/4   ","1/3   ","5/12  ","1/2   ",&
       "7/12  ","2/3   ","3/4   ","5/6   ","11/12 ","      "/)
    character*1, parameter :: xyz(3) = (/"x","y","z"/)
    real*8, parameter :: eps = 1d-5

    logical :: ok, iszero
    integer :: i1, i2, i, j, k
    character(len=mlen) :: strout(c%neqv*c%ncv)
    real*8 :: xtrans, rotaxis(3), tint(3), wred(3)
    character(len=:), allocatable :: caxc, caxx
    character(len=mlen), allocatable :: rotchar(:)
    real*8, allocatable :: raxc2(:,:)
    type(symop_class), allocatable :: cl(:)

    ! initialize the output strings
    i = 0
    do i1 = 1, c%ncv
       do i2 = 1, c%neqv
          i = i + 1
          strout(i) = "<not found>"
       end do
    end do

    ! Classify the operations. Everything that depends only on the rotation
    ! part is computed once per rotation (cl); the Hermann-Mauguin symbol is
    ! then completed for each operation from its own translation, centering
    ! vector included, so the centered copies get their own symbol. Exotic
    ! e-glides are reported as the simpler single letter.
    allocate(rotchar(c%neqv*c%ncv),raxc2(3,c%neqv),cl(c%neqv))
    raxc2 = 0d0
    do i2 = 1, c%neqv
       call symop_classify(c,c%rotm(:,1:3,i2),cl(i2))
       raxc2(:,i2) = cl(i2)%axis
    end do
    i = 0
    do i1 = 1, c%ncv
       do i2 = 1, c%neqv
          i = i + 1
          ! the symbol has to describe the operation this row prints, and the
          ! row prints the translation reduced modulo the lattice (the rfrac
          ! table below), so reduce it the same way before classifying: a
          ! lattice translation moves the element and can change its symbol
          do j = 1, 3
             wred(j) = c%rotm(j,4,i2) + c%cen(j,i1)
             if (abs(wred(j) - nint(wred(j))) < symprec) then
                wred(j) = 0d0
             else
                wred(j) = wred(j) - ceiling(wred(j))
             end if
          end do
          tint = matmul(cl(i2)%pmat,wred)
          rotchar(i) = symop_symbol(c,cl(i2),tint)
       end do
    end do
    deallocate(cl)

    ! now the operation in crystallographic notation (+x -y +z)
    i = 0
    main: do i1 = 1, c%ncv
       loopi: do i2 = 1, c%neqv
          i = i + 1
          strout(i) = ""

          do j = 1, 3
             ! translation
             ok = .false.
             do k = 1, 25
                xtrans = c%rotm(j,4,i2)+c%cen(j,i1) - rfrac(k)
                xtrans = xtrans - nint(xtrans)
                if (abs(xtrans) < symprec) then
                   ok = .true.
                   strout(i) = trim(strout(i)) // sfrac(k)
                   iszero = (k == 13) .or. (k == 1) .or. (k == 25)
                   exit
                end if
             end do
             if (.not.ok) then
                strout(i) = "<not found>"
                cycle loopi
             end if

             ! rotation
             do k = 1, 3
                if (abs(c%rotm(j,k,i2) - 1d0) < symprec) then
                   if (iszero) then
                      strout(i) = trim(strout(i)) // xyz(k)
                   else
                      strout(i) = trim(strout(i)) // "+" // xyz(k)
                   end if
                   iszero = .false.
                elseif (abs(c%rotm(j,k,i2) + 1d0) < symprec) then
                   strout(i) = trim(strout(i)) // "-" // xyz(k)
                   iszero = .false.
                elseif (abs(c%rotm(j,k,i2)) > symprec) then
                   strout(i) = "<not found>"
                   cycle loopi
                end if
             end do

             ! the comma
             if (j < 3) &
                strout(i) = trim(strout(i)) // ","
          end do
       end do loopi
    end do main

    ! operation strings (crystallographic notation)
    if (present(strfin)) strfin = strout

    ! save HM operations and axes
    if (present(hmsym) .or. present(axcr)) then
       i = 0
       do i1 = 1, c%ncv
          do i2 = 1, c%neqv
             i = i + 1
             if (present(hmsym)) hmsym(i) = rotchar(i)
             if (present(axcr)) axcr(:,i) = raxc2(:,i2)
          end do
       end do
    end if

    ! text dump to uout (only when no output array was requested)
    if (.not.present(strfin) .and. .not.present(hmsym) .and. .not.present(axcr)) then
       write(uout,'("+ List of symmetry operations in crystallographic notation:")')
       write(uout,'("# number: operation ## HM symbol ## axis (cryst.) ## axis (Cartesian)")')
       i = 0
       do i1 = 1, c%ncv
          do i2 = 1, c%neqv
             i = i + 1
             if (all(abs(raxc2(:,i2)) < eps)) then
                caxc = ""
                caxx = ""
             else
                rotaxis = raxc2(:,i2)
                if (all(abs(rotaxis - nint(rotaxis)) < eps)) then
                   caxc = "[" // string(nint(rotaxis(1))) // "," //&
                      string(nint(rotaxis(2))) // "," // string(nint(rotaxis(3))) // "]"
                else
                   caxc = "[" // string(rotaxis(1),'f',decimal=1) // "," //&
                      string(rotaxis(2),'f',decimal=1) // "," // string(rotaxis(3),'f',decimal=1) // "]"
                end if
                rotaxis = c%x2c(rotaxis)
                rotaxis = rotaxis / norm2(rotaxis)
                caxx = "[" // string(rotaxis(1),'f',decimal=3) // "," //&
                   string(rotaxis(2),'f',decimal=3) // "," // string(rotaxis(3),'f',decimal=3) // "]"
             end if
             write (uout,'("   ",A,": ",A," ## ",A," ## ",A," ## ",A)') &
                string(i,length=3,justify=ioj_right), trim(strout(i)), trim(rotchar(i)),&
                trim(caxc), trim(caxx)
          end do
       end do
       write (uout,*)
    end if
    deallocate(rotchar,raxc2)

  end subroutine struct_report_symxyz

  !> Write the field info to a JSON object. The structure object to
  !> json with root p.
  module subroutine struct_write_json(c,json,p)
    use json_module, only: json_value, json_core
    class(crystal), intent(inout) :: c
    type(json_core), intent(inout) :: json
    type(json_value), pointer, intent(inout) :: p

    type(json_value), pointer :: s, ap, arr

    integer :: i
    character(len=mlen), allocatable :: strfin(:)
    real*8 :: rnn2

    if (.not.c%isinit) return
    call json%create_object(s,'structure')
    call json%add(p,s)

    call json%add(s,'cell_lengths',c%aa)
    call json%add(s,'cell_angles',c%bb)
    call json%add(s,'cell_volume',c%omega)
    call json%add(s,'crys_to_cart_matrix',reshape(c%m_x2c,(/9/)))
    call json%add(s,'cart_to_crys_matrix',reshape(c%m_c2x,(/9/)))

    call json%add(s,'is_molecule',c%ismolecule)
    call json%add(s,'molecule_centering_vector',c%molx0)
    call json%add(s,'molecular_cell_border',c%molborder)
    call json%add(s,'periodicity',3-c%nlvac)

    call json%add(s,'number_of_species',c%nspc)
    call json%create_array(arr,'species')
    call json%add(s,arr)
    do i = 1, c%nspc
       call json%create_object(ap,'')
       call json%add(ap,'id',i)
       call json%add(ap,'name',trim(c%spc(i)%name))
       call json%add(ap,'atomic_number',c%spc(i)%z)
       call json%add(arr,ap)
       nullify(ap)
    end do
    nullify(arr)

    call json%add(s,'number_of_nonequivalent_atoms',c%nneq)
    call json%create_array(arr,'nonequivalent_atoms')
    call json%add(s,arr)
    do i = 1, c%nneq
       call json%create_object(ap,'')
       call json%add(ap,'id',i)
       call json%add(ap,'species',c%at(i)%is)
       call json%add(ap,'fractional_coordinates',c%at(i)%x(:))
       call json%add(ap,'cartesian_coordinates',c%at(i)%r(:))
       call json%add(ap,'multiplicity',c%at(i)%mult)
       call json%add(ap,'wyckoff_letter',c%at(i)%wyc)
       rnn2 = c%get_rnn2(i)
       call json%add(ap,'half_nn_distance',rnn2)
       call json%add(arr,ap)
       nullify(ap)
    end do
    nullify(arr)

    call json%add(s,'number_of_cell_atoms',c%ncel)
    call json%create_array(arr,'cell_atoms')
    call json%add(s,arr)
    do i = 1, c%ncel
       call json%create_object(ap,'')
       call json%add(ap,'id',i)
       call json%add(ap,'species',c%atcel(i)%is)
       call json%add(ap,'fractional_coordinates',c%atcel(i)%x(:))
       call json%add(ap,'cartesian_coordinates',c%atcel(i)%r(:))
       call json%add(ap,'nonequivalent_id',c%atcel(i)%idx)
       call json%add(ap,'symop_to_nneq',c%atcel(i)%ir)
       call json%add(ap,'centering_vector_to_nneq',c%atcel(i)%ic)
       call json%add(ap,'lattice_vector_to_nneq',c%atcel(i)%lvec)
       call json%add(arr,ap)
       nullify(ap)
    end do
    nullify(arr)

    if (.not.c%ismolecule) then
       call json%add(s,'have_symmetry',c%havesym > 0)
       if (c%spgavail) then
          call json%add(s,'space_group_hm',trim(c%spg%international_symbol))
          call json%add(s,'space_group_ita_number',c%spg%spacegroup_number)
       end if
       call json%add(s,'number_of_symops',c%neqv)

       allocate(strfin(c%neqv*c%ncv))
       call c%struct_report_symxyz(strfin)
       call json%create_array(arr,'symops')
       call json%add(s,arr)
       do i = 1, c%neqv
          call json%create_object(ap,'')
          call json%add(ap,'id',i)
          call json%add(ap,'operation',trim(strfin(i)))
          call json%add(ap,'rotation',reshape(c%rotm(1:3,1:3,i),(/9/)))
          call json%add(ap,'translation',c%rotm(:,4,i))
          call json%add(arr,ap)
          nullify(ap)
       end do
       nullify(arr)

       call json%add(s,'number_of_centering_vectors',c%ncv)
       call json%add(s,'centering_vectors',reshape(c%cen(1:3,1:c%ncv),(/3*c%ncv/)))
    endif
    call json%add(s,'number_of_molecular_fragments',c%nmol)
    nullify(s)

  end subroutine struct_write_json

  !> Write the structure to a file. Use the format derived from the
  !> extension of file and use default values for all options. If
  !> error, return a non-zero errmsg. The optional arguments apply
  !> only to the formats that support them: rklength writes a k-point
  !> grid with that length (espresso, FHIaims, CASTEP), nosym writes
  !> the structure without using the symmetry (cif, d12, res),
  !> cartesian writes Cartesian instead of fractional atomic
  !> coordinates (FHIaims), and docell adds the unit cell to the 3D
  !> model (obj, ply, off).
  module subroutine write_any_file(c,file,errmsg,iwformat,rklength,nosym,cartesian,&
     docell,ti,forces,verbose,external)
    use tools_io, only: lower, equal, file_writable
    use param, only: &
       isformat_w_unknown, isformat_w_xyz, isformat_w_gjf, isformat_w_cml, isformat_w_obj,&
       isformat_w_ply, isformat_w_off, isformat_w_gaussian_periodic, isformat_w_qein,&
       isformat_w_aimsin, isformat_w_vasp, isformat_w_abinit, isformat_w_elk,&
       isformat_w_tessel,&
       isformat_w_critic, isformat_w_cif, isformat_w_crystal, isformat_w_shelx,&
       isformat_w_octave, isformat_w_dcpdb, isformat_w_gulp, isformat_w_lammps,&
       isformat_w_siesta_fdf, isformat_w_siesta_struct, isformat_w_dftbp_hsd,&
       isformat_w_dftbp_gen, isformat_w_pyscf, isformat_w_tinkerfrac, isformat_w_pdb,&
       isformat_w_castepcell, isformat_w_alamode
    class(crystal), intent(inout) :: c
    character*(*), intent(in) :: file
    character(len=:), allocatable, intent(inout) :: errmsg
    integer, intent(in), optional :: iwformat
    real*8, intent(in), optional :: rklength
    logical, intent(in), optional :: nosym
    logical, intent(in), optional :: cartesian
    logical, intent(in), optional :: docell
    type(thread_info), intent(in), optional :: ti
    logical, intent(in), optional :: forces
    logical, intent(in), optional :: verbose
    logical, intent(in), optional :: external

    integer :: isformat, idx
    logical :: dosym, frac, verbose_, external_

    ! process the optional arguments
    dosym = .true.
    if (present(nosym)) dosym = .not.nosym
    frac = .true.
    if (present(cartesian)) frac = .not.cartesian
    verbose_ = .false.
    if (present(verbose)) verbose_ = verbose
    external_ = .false.
    if (present(external)) external_ = external

    ! detect the format
    errmsg = ""
    if (present(iwformat)) then
       isformat = iwformat
    else
       call struct_detect_write_format(file,isformat)
       if (isformat == isformat_w_unknown) then
          errmsg = "Unknown extension: " // file
          return
       end if
    end if

    ! Check that the destination can be written before handing over to
    ! the format writers
    if (.not.file_writable(file,ti=ti)) then
       errmsg = "Could not open file for writing: " // file
       return
    end if

    ! the materials of an obj file go to a second file, with the same
    ! name and the mtl extension
    if (isformat == isformat_w_obj) then
       idx = index(file,'.',.true.)
       if (idx == 0) then
          errmsg = "The name of an obj file needs an extension: " // file
          return
       end if
       if (.not.file_writable(file(1:idx-1) // ".mtl",ti=ti)) then
          errmsg = "Could not open file for writing: " // file(1:idx-1) // ".mtl"
          return
       end if
    end if

    if (isformat == isformat_w_xyz) then
       call c%write_mol(file,isformat_w_xyz,ti=ti)
    elseif (isformat == isformat_w_gjf) then
       call c%write_mol(file,isformat_w_gjf,ti=ti)
    elseif (isformat == isformat_w_cml) then
       call c%write_mol(file,isformat_w_cml,ti=ti)
    elseif (isformat == isformat_w_obj) then
       call c%write_3dmodel(file,'obj',docell0=docell,ti=ti)
    elseif (isformat == isformat_w_ply) then
       call c%write_3dmodel(file,'ply',docell0=docell,ti=ti)
    elseif (isformat == isformat_w_off) then
       call c%write_3dmodel(file,'off',docell0=docell,ti=ti)
    elseif (isformat == isformat_w_gaussian_periodic) then
       call c%write_gaussian(file,ti=ti)
    elseif (isformat == isformat_w_qein) then
       call c%write_espresso(file,rklength=rklength,ti=ti,forces=forces)
    elseif (isformat == isformat_w_aimsin) then
       call c%write_fhi(file,frac,rklength=rklength,ti=ti,errmsg=errmsg)
    elseif (isformat == isformat_w_vasp) then
       call c%write_vasp(file,verbose_,ti=ti)
    elseif (isformat == isformat_w_abinit) then
       call c%write_abinit(file,ti=ti)
    elseif (isformat == isformat_w_elk) then
       call c%write_elk(file,ti=ti)
    elseif (isformat == isformat_w_tessel) then
       call c%write_tessel(file,ti=ti)
    elseif (isformat == isformat_w_critic) then
       call c%write_critic(file,ti=ti)
    elseif (isformat == isformat_w_cif) then
       call c%write_cif(file,dosym,ti=ti)
    elseif (isformat == isformat_w_crystal) then
       call c%write_d12(file,dosym,external_,ti=ti,errmsg=errmsg)
    elseif (isformat == isformat_w_shelx) then
       if (dosym) then
          ! 1 = use symmetry and warn if the centering is not found; -1 = quiet
          call c%write_res(file,merge(1,-1,verbose_),ti=ti)
       else
          call c%write_res(file,0,ti=ti)
       end if
    elseif (isformat == isformat_w_octave) then
       call c%write_escher(file,ti=ti)
    elseif (isformat == isformat_w_dcpdb) then
       call c%write_db(file,ti=ti)
    elseif (isformat == isformat_w_gulp) then
       call c%write_gulp(file,ti=ti)
    elseif (isformat == isformat_w_lammps) then
       call c%write_lammps(file,ti=ti,errmsg=errmsg)
    elseif (isformat == isformat_w_siesta_fdf) then
       call c%write_siesta_fdf(file,ti=ti)
    elseif (isformat == isformat_w_siesta_struct) then
       call c%write_siesta_in(file,ti=ti)
    elseif (isformat == isformat_w_dftbp_hsd) then
       call c%write_dftbp_hsd(file,ti=ti)
    elseif (isformat == isformat_w_dftbp_gen) then
       call c%write_dftbp_gen(file,ti=ti)
    elseif (isformat == isformat_w_pyscf) then
       call c%write_pyscf(file,ti=ti)
    elseif (isformat == isformat_w_tinkerfrac) then
       call c%write_tinkerfrac(file,ti=ti,errmsg=errmsg)
    elseif (isformat == isformat_w_pdb) then
       call c%write_pdb(c,file,ti=ti)
    elseif (isformat == isformat_w_castepcell) then
       call c%write_castep_cell(file,rklength=rklength,ti=ti)
    elseif (isformat == isformat_w_alamode) then
       call c%write_alamode(file,ti=ti)
    end if

  end subroutine write_any_file

  !> Write a file containing a finite piece of the crystal structure
  !> in any of the writable formats (isformat_w_*). The xyz, gjf and
  !> cml formats are written directly from the fragment; for any other
  !> format, a molecular crystal is built from the fragment and written
  !> with write_any_file (rklength0, nosym0, cartesian0, verbose0 and
  !> external0 are passed to it). ix is the number of unit cells to
  !> plot. If doborder is .true., add all atoms at the border. If
  !> onemotif is .true., write all molecules in the unit cell. If
  !> molmotif is .true., complete molecules with atoms in adjacent
  !> cells. If environ is true, write all molecules up to a distance
  !> renv (bohr) from the origin. If lnmer, partition the resulting
  !> list of molecules into n-mers, up to nth order. If rsph (bohr) is
  !> positive, then use all atoms in a sphere around xsph (cryst.). If
  !> rcub (bohr) is positive, use all atoms in a cube around xcub
  !> (cryst.). If luout is present, return the LU in that argument
  !> and do not close the file.
  module subroutine write_mol(c,file,isformat,ix0,doborder0,onemotif0,molmotif0,&
     environ0,renv0,lnmer0,nmer0,rsph0,xsph0,rcub0,xcub0,usenames0,rklength0,&
     nosym0,cartesian0,verbose0,external0,luout,ti)
    use crystalseedmod, only: crystalseed
    use global, only: dunit0, iunit, iunitname0
    use tools_math, only: nchoosek, comb
    use tools_io, only: ferror, faterr, uout, string, ioj_left, string, ioj_right,&
       splitext
    use fragmentmod, only: fragment
    use param, only: isformat_w_xyz, isformat_w_gjf, isformat_w_cml
    class(crystal), intent(inout) :: c
    character*(*), intent(in) :: file
    integer, intent(in) :: isformat
    integer, intent(in), optional :: ix0(3)
    logical, intent(in), optional :: doborder0, onemotif0, molmotif0, environ0
    real*8, intent(in), optional :: renv0
    logical, intent(in), optional :: lnmer0
    integer, intent(in), optional :: nmer0
    real*8, intent(in), optional :: rsph0, xsph0(3)
    real*8, intent(in), optional :: rcub0, xcub0(3)
    logical, intent(in), optional :: usenames0
    real*8, intent(in), optional :: rklength0
    logical, intent(in), optional :: nosym0, cartesian0, verbose0, external0
    integer, intent(out), optional :: luout
    type(thread_info), intent(in), optional :: ti

    type(fragment) :: fr
    type(fragment), allocatable :: fr0(:)
    logical, allocatable :: isdiscrete(:)
    integer :: i, j, k, l, nmol
    integer :: ncomb, nlimj, icount, ic, iat
    integer, allocatable :: icomb(:), origmol(:), idmolf(:), lvecf(:,:), allcon(:,:)
    character(len=:), allocatable :: wroot, wext, file0, froot
    real*8, allocatable :: cmlist(:,:), comc(:,:)
    real*8 :: xcm(3)
    integer :: ix(3)
    logical :: doborder, onemotif, molmotif, environ
    real*8 :: renv
    logical :: lnmer, usenames
    integer :: nmer
    real*8 :: rsph, xsph(3)
    real*8 :: rcub, xcub(3)

    ! set the default options
    ix = 1
    doborder = .false.
    onemotif = .false.
    molmotif = .false.
    environ = .false.
    renv = 0d0
    lnmer = .false.
    nmer = 1
    rsph = -1d0
    xsph = 0d0
    rcub = -1d0
    xcub = 0d0
    usenames = .false.
    if (present(ix0)) ix = ix0
    if (present(doborder0)) doborder = doborder0
    if (present(onemotif0)) onemotif = onemotif0
    if (present(molmotif0)) molmotif = molmotif0
    if (present(environ0)) environ = environ0
    if (present(renv0)) renv = renv0
    if (present(lnmer0)) lnmer = lnmer0
    if (present(nmer0)) nmer = nmer0
    if (present(rsph0)) rsph = rsph0
    if (present(xsph0)) xsph = xsph0
    if (present(rcub0)) rcub = rcub0
    if (present(xcub0)) xcub = xcub0
    if (present(usenames0)) usenames = usenames0

    ! determine the fragments
    if (onemotif) then
       call fr%merge_array(c%mol(1:c%nmol),.false.)
       allocate(fr0(c%nmol))
       fr0 = c%mol
       nmol = c%nmol
    elseif (environ) then
       ! all whole molecules whose center of mass is within renv of the
       ! origin, plus the whole cell motif; then recover the identity and
       ! the center of mass of each, for the report below
       fr = c%listatoms_molcenter(rsph=renv,xsph=(/0d0,0d0,0d0/),alwaysmain=.true.,fr0=fr0)
       nmol = size(fr0,1)
       allocate(cmlist(3,nmol),origmol(nmol))
       do i = 1, nmol
          cmlist(:,i) = fr0(i)%cmass()
          origmol(i) = c%idatcelmol(1,fr0(i)%at(1)%cidx)
       end do
    else
       if (rcub > 0) then
          fr = c%listatoms_sphcub(rcub=rcub,xcub=xcub)
       elseif (rsph > 0) then
          fr = c%listatoms_sphcub(rsph=rsph,xsph=xsph)
       else
          fr = c%listatoms_cells(ix,doborder)
       endif
       if (molmotif) then
          call c%listmolecules(fr,nmol,fr0,isdiscrete)
          call fr%merge_array(fr0,.false.)
       end if
    end if

    if (lnmer .and..not.allocated(fr0)) &
       call ferror('write_mol','ONEMOTIF, MOLMOTIF, or ENVIRON are necessary with NMER',faterr)

    ! If environ, report the identities of all the molecules in the environment
    if (environ) then
       write (uout,'("+ List of fragments in the molecular environment")')
       write (uout,'("  Number of fragments: ",A)') string(nmol)
       write (uout,'("  Fragment number Id with nat atoms at center-of-mass comes from")')
       write (uout,'("  from fragment idmol in the Wigner-Seitz cell translated by")')
       write (uout,'("  lattice vector lvec.")')
       write (uout,'("# Id nat               Center of mass          idmol     lvec")')
       do i = 1, nmol
          if (c%ismolecule) then
             xcm = cmlist(:,i) * dunit0(iunit)
          else
             xcm = c%c2x(cmlist(:,i))
          end if
          write (uout,'(99("  ",A))') string(i,3,ioj_left), string(fr0(i)%nat,4,ioj_left),&
             (string(xcm(j),'f',10,6,3),j=1,3), string(origmol(i)), &
             (string(nint(fr0(i)%at(1)%x(j)-c%mol(origmol(i))%at(1)%x(j)),3,ioj_right),j=1,3)
       end do
       write (uout,*)
    end if

    ! precompute per-fragment metadata for the n-mer tables below: the
    ! cell-motif molecule id, the home-cell lattice vector, and the
    ! (Cartesian, bohr) center of mass used for the inter-monomer distances.
    if (lnmer .and. allocated(c%idatcelmol)) then
       allocate(idmolf(nmol),lvecf(3,nmol),comc(3,nmol))
       do i = 1, nmol
          ic = fr0(i)%at(1)%cidx
          idmolf(i) = c%idatcelmol(1,ic)
          iat = c%idatcelmol(2,ic)
          lvecf(:,i) = nint(fr0(i)%at(1)%x - c%mol(idmolf(i))%at(iat)%x)
          comc(:,i) = fr0(i)%cmass()
       end do
    end if

    ! if this is a molecule, translate to the proper origin
    if (c%ismolecule) then
       do i = 1, fr%nat
          fr%at(i)%r = fr%at(i)%r + c%molx0
       end do
       if (allocated(fr0)) then
          do i = 1, nmol
             do j = 1, fr0(i)%nat
                fr0(i)%at(j)%r = fr0(i)%at(j)%r + c%molx0
             end do
          end do
       end if
    end if

    if (.not.lnmer) then
       ! normal write
       call dowrite(file,fr,ti=ti)
    else
       call splitext(file,wroot,wext)
       if (len(wext) > 0) wext = "." // wext
       do i = 1, nmer
          ! generate the n-mers of size i, write their files (named
          ! <root>_<type>_<counter>.<ext>) and store the list of constituent
          ! monomers (allcon(1:i,counter)) for the tables below.
          froot = trim(wroot) // "_" // nmer_name(i) // "_"
          if (i == 1) then
             if (nmer == 1) then
                nlimj = nmol
             else
                nlimj = c%nmol
             end if
             ! monomers
             allocate(allcon(1,max(nlimj,1)))
             icount = 0
             do j = 1, nlimj
                icount = icount + 1
                allcon(1,icount) = j
                file0 = froot // string(icount) // wext
                call dowrite(file0,fr0(j),ti=ti)
             end do
          else
             ! n-mers of order i: the first monomer is always one from the
             ! main cell, so that n-mers related to each other by a lattice
             ! translation are written once
             ncomb = nchoosek(nmol,i-1)
             allocate(icomb(i-1),allcon(i,max(c%nmol*ncomb,1)))
             icount = 0
             do l = 1, c%nmol
                do j = 1, ncomb
                   call comb(nmol,i-1,j,icomb)
                   if (any(icomb == l)) cycle
                   icount = icount + 1
                   allcon(1,icount) = l
                   allcon(2:i,icount) = icomb(1:i-1)
                   fr = fr0(l)
                   do k = 1, i-1
                      call fr%append(fr0(icomb(k)))
                   end do
                   file0 = froot // string(icount) // wext
                   call dowrite(file0,fr,ti=ti)
                end do
             end do
             deallocate(icomb)
          end if

          ! identity table and, for n>=2, the inter-monomer distance table
          call nmer_idtable(i,allcon,icount)
          if (i >= 2) call nmer_disttable(i,allcon,icount)
          deallocate(allcon)
       end do
    end if

  contains
    subroutine dowrite(fileo,fro,ti)
      character*(*) :: fileo
      type(fragment) :: fro
      type(thread_info), intent(in), optional :: ti

      type(crystalseed) :: seed
      type(crystal) :: caux
      character(len=:), allocatable :: errmsg

      if (isformat == isformat_w_xyz) then
         call fro%writexyz(fileo,usenames,ti=ti)
      elseif (isformat == isformat_w_gjf) then
         call fro%writegjf(fileo,ti=ti)
      elseif (isformat == isformat_w_cml) then
         if (c%ismolecule) then
            call fro%writecml(fileo,luout=luout,ti=ti)
         else
            call fro%writecml(fileo,c%m_x2c,luout=luout,ti=ti)
         end if
      else
         ! any other format: build a molecule from the fragment and
         ! use the corresponding structure writer. A fragment from a
         ! non-discrete molecule (chain, layer) is still a finite
         ! list of atoms, so it is written as a molecule too. The
         ! point group is not needed for writing.
         call seed%from_fragment(fro,allow_nondiscrete0=.true.)
         seed%findsym = 0
         call caux%struct_new(seed,errmsg,ti=ti)
         if (len_trim(errmsg) > 0) &
            call ferror("write_mol",errmsg,faterr)
         call caux%write_any_file(fileo,errmsg,iwformat=isformat,rklength=rklength0,&
            nosym=nosym0,cartesian=cartesian0,verbose=verbose0,external=external0,ti=ti)
         if (len_trim(errmsg) > 0) &
            call ferror("write_mol",errmsg,faterr)
      endif

    end subroutine dowrite

    !> Singular name of an n-mer of size isize (monomer, dimer, ...).
    !> Write the identity table for the n-mers of size isize. con(1:isize,n)
    !> are the constituent monomers (fragment indices) of the n-th n-mer, and
    !> ntot is the number of n-mers. Each row gives the n-mer label and, for
    !> each monomer, its cell-motif id and (except for the first) its
    !> home-cell lattice vector.
    subroutine nmer_idtable(isize,con,ntot)
      integer, intent(in) :: isize, con(:,:), ntot
      integer :: n, m, id, lw
      character(len=:), allocatable :: nm, str

      nm = nmer_name(isize)
      lw = len(nm) + 7
      write (uout,'("+ List of ",A,"s written: ",A)') nm, string(ntot)
      write (uout,'("# Files are named <root>_",A,"_<n>",A)') nm, wext
      write (uout,'("# id = index of the monomer in the main cell")')
      write (uout,'("# lvec = lattice vector")')

      ! header
      str = "# " // string(nm,lw,ioj_left)
      do m = 1, isize
         str = str // "  " // string("id"//string(m),4,ioj_right)
         if (m > 1) &
            str = str // "  " // string("lvec"//string(m),11,ioj_right)
      end do
      write (uout,'(A)') str

      ! rows
      do n = 1, ntot
         str = "  " // string(nm//"_"//string(n),lw,ioj_left)
         do m = 1, isize
            id = con(m,n)
            str = str // "  " // string(idmolf(id),4,ioj_right)
            if (m > 1) &
               str = str // "  " // string(lvecf(1,id),3,ioj_right) // &
               string(lvecf(2,id),4,ioj_right) // string(lvecf(3,id),4,ioj_right)
         end do
         write (uout,'(A)') str
      end do
      write (uout,*)
    end subroutine nmer_idtable

    !> Write the table of the isize*(isize-1)/2 distances between the centers
    !> of mass of all monomer pairs in each n-mer of size isize.
    subroutine nmer_disttable(isize,con,ntot)
      integer, intent(in) :: isize, con(:,:), ntot
      integer :: n, a, b, lw
      real*8 :: d
      character(len=:), allocatable :: nm, str

      nm = nmer_name(isize)
      lw = len(nm) + 7
      write (uout,'("+ Distances between monomer pairs in the ",A,"s (",A,")")') &
         nm, trim(iunitname0(iunit))

      ! header
      str = "# " // string(nm,lw,ioj_left)
      do a = 1, isize
         do b = a+1, isize
            str = str // "  " // string("d("//string(a)//"-"//string(b)//")",10,ioj_right)
         end do
      end do
      write (uout,'(A)') str

      ! rows
      do n = 1, ntot
         str = "  " // string(nm//"_"//string(n),lw,ioj_left)
         do a = 1, isize
            do b = a+1, isize
               d = norm2(comc(:,con(a,n)) - comc(:,con(b,n))) * dunit0(iunit)
               str = str // "  " // string(d,'f',10,4,ioj_right)
            end do
         end do
         write (uout,'(A)') str
      end do
      write (uout,*)
    end subroutine nmer_disttable

  end subroutine write_mol

  !> Write an obj/ply/off file containing the crystal structure. fmt
  !> can be one of obj, ply, or off. ix is the number of unit cells to
  !> plot. If doborder is .true., add all atoms at the border. If
  !> onemotif is .true., write all molecules in the unit cell. If
  !> molmotif is .true., complete molecules with atoms in adjacent
  !> cells. If docell, add sticks for the unit cell limits. If
  !> domolcell, add sticks tfor the molecular cell. If rsph (bohr) is
  !> positive, then use all atoms in a sphere around xsph (cryst.). If
  !> rcub (bohr) is positive, use all atoms in a cube around xcub
  !> (cryst.). If gr0 is present, then return the graphics handle and
  !> do not close the files.
  module subroutine write_3dmodel(c,file,fmt,ix0,doborder0,onemotif0,molmotif0,&
     docell0,domolcell0,rsph0,xsph0,rcub0,xcub0,gr0,ti)
    use graphics, only: grhandle
    use fragmentmod, only: fragment
    use tools_io, only: equal
    use param, only: maxzat, atmcov, jmlcol
    class(crystal), intent(inout) :: c
    character*(*), intent(in) :: file
    character*3, intent(in) :: fmt
    integer, intent(in), optional :: ix0(3)
    logical, intent(in), optional :: doborder0, onemotif0, molmotif0
    logical, intent(in), optional :: docell0, domolcell0
    real*8, intent(in), optional :: rsph0, xsph0(3)
    real*8, intent(in), optional :: rcub0, xcub0(3)
    type(grhandle), intent(out), optional :: gr0
    type(thread_info), intent(in), optional :: ti

    integer :: i, j
    real*8 :: d, xd(3), x0(3), x1(3), rr
    type(fragment) :: fr
    type(fragment), allocatable :: fr0(:)
    logical, allocatable :: isdiscrete(:)
    integer :: nmol
    type(grhandle) :: gr
    integer :: ix(3)
    logical :: doborder, onemotif, molmotif
    logical :: docell, domolcell
    real*8 :: rsph, xsph(3)
    real*8 :: rcub, xcub(3)

    real*8, parameter :: rfac = 1.4d0
    real*8, parameter :: x0cell(3,2,12) = reshape((/&
       0d0, 0d0, 0d0,   0d0, 0d0, 1d0,&
       0d0, 0d0, 0d0,   0d0, 1d0, 0d0,&
       0d0, 0d0, 0d0,   1d0, 0d0, 0d0,&
       1d0, 0d0, 0d0,   1d0, 1d0, 0d0,&
       1d0, 1d0, 0d0,   0d0, 1d0, 0d0,&
       0d0, 1d0, 0d0,   0d0, 1d0, 1d0,&
       0d0, 1d0, 1d0,   0d0, 0d0, 1d0,&
       0d0, 0d0, 1d0,   1d0, 0d0, 1d0,&
       1d0, 0d0, 1d0,   1d0, 0d0, 0d0,&
       1d0, 1d0, 1d0,   0d0, 1d0, 1d0,&
       1d0, 1d0, 1d0,   1d0, 0d0, 1d0,&
       1d0, 1d0, 1d0,   1d0, 1d0, 0d0/),shape(x0cell))

    ! set default values
    ix = 1
    doborder = .false.
    onemotif = .false.
    molmotif = .false.
    docell = .false.
    domolcell = .false.
    rsph = -1d0
    xsph = 0d0
    rcub = -1d0
    xcub = 0d0
    if (present(ix0)) ix = ix0
    if (present(doborder0)) doborder = doborder0
    if (present(onemotif0)) onemotif = onemotif0
    if (present(molmotif0)) molmotif = molmotif0
    if (present(docell0)) docell = docell0
    if (present(domolcell0)) domolcell = domolcell0
    if (present(rsph0)) rsph = rsph0
    if (present(xsph0)) xsph = xsph0
    if (present(rcub0)) rcub = rcub0
    if (present(xcub0)) xcub = xcub0

    ! open and get the atom list
    if (onemotif) then
       call fr%merge_array(c%mol(1:c%nmol),.false.)
    else
       if (rcub > 0) then
          fr = c%listatoms_sphcub(rcub=rcub,xcub=xcub)
       elseif (rsph > 0) then
          fr = c%listatoms_sphcub(rsph=rsph,xsph=xsph)
       else
          fr = c%listatoms_cells(ix,doborder)
       endif
       if (molmotif) then
          call c%listmolecules(fr,nmol,fr0,isdiscrete)
          call fr%merge_array(fr0,.false.)
       end if
    end if

    ! if this is a molecule, translate to the proper origin
    if (c%ismolecule) then
       do i = 1, fr%nat
          fr%at(i)%r = fr%at(i)%r + c%molx0
       end do
    end if

    call gr%open(fmt,file,ti=ti)

    ! add the balls
    do i = 1, fr%nat
       if (fr%spc(fr%at(i)%is)%z > maxzat) then
          rr = 0.21d0
       else
          rr = 0.6d0*atmcov(fr%spc(fr%at(i)%is)%z)
       endif
       call gr%ball(fr%at(i)%r,JMLcol(:,fr%spc(fr%at(i)%is)%z),rr)
    end do

    ! add the sticks
    do i = 1, fr%nat
       do j = i+1, fr%nat
          if (fr%spc(fr%at(i)%is)%z > maxzat .or. fr%spc(fr%at(j)%is)%z > maxzat) cycle
          xd = fr%at(i)%r - fr%at(j)%r
          d = norm2(xd)
          if (d < (atmcov(fr%spc(fr%at(i)%is)%z) + atmcov(fr%spc(fr%at(j)%is)%z)) * rfac) then
             xd = fr%at(i)%r + 0.5d0 * (fr%at(j)%r - fr%at(i)%r)
             call gr%stick(fr%at(i)%r,xd,JMLcol(:,fr%spc(fr%at(i)%is)%z),0.05d0)
             call gr%stick(fr%at(j)%r,xd,JMLcol(:,fr%spc(fr%at(j)%is)%z),0.05d0)
          end if
       end do
    end do

    ! add the cell
    if (docell) then
       do i = 1, 12
          x0 = c%x2c(x0cell(:,1,i)) + c%molx0
          x1 = c%x2c(x0cell(:,2,i)) + c%molx0
          call gr%stick(x0,x1,(/255,0,0/),0.03d0)
       end do
    end if

    ! add the molecular cell
    if (domolcell .and. c%ismolecule) then
       do i = 1, 12
          x0 = x0cell(:,1,i)
          x1 = x0cell(:,2,i)
          do j = 1, 3
             if (abs(x0(j)) < 1d-12) x0(j) = c%molborder(j)
             if (abs(x0(j)-1d0) < 1d-12) x0(j) = 1d0-c%molborder(j)
             if (abs(x1(j)) < 1d-12) x1(j) = c%molborder(j)
             if (abs(x1(j)-1d0) < 1d-12) x1(j) = 1d0-c%molborder(j)
          end do
          x0 = c%x2c(x0) + c%molx0
          x1 = c%x2c(x1) + c%molx0
          call gr%stick(x0,x1,(/0,0,255/),0.03d0)
       end do
    end if

    ! close or give the handles to the calling routine, cleanup
    if (present(gr0)) then
       gr0 = gr
    else
       call gr%close(ti=ti)
    end if

    if (allocated(fr0)) deallocate(fr0)

  end subroutine write_3dmodel

  !> Write a quantum espresso input template
  module subroutine write_espresso(c,file,rklength,ti,forces)
    use tools_io, only: fopen_write, lower, fclose, string
    use param, only: atmass
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    real*8, intent(in), optional :: rklength
    type(thread_info), intent(in), optional :: ti
    logical, intent(in), optional :: forces

    integer :: i, lu, nk(3)
    real*8 :: rk
    logical :: forces_

    rk = 40d0
    if (present(rklength)) rk = rklength
    forces_ = .false.
    if (present(forces)) forces_ = forces

    lu = fopen_write(file,ti=ti)
    write (lu,'("&control")')
    write (lu,'(" title=''crystal'',")')
    write (lu,'(" prefix=''crystal'',")')
    write (lu,'(" pseudo_dir=''.'',")')
    if (forces_) then
       ! a single-point calculation with forces (displaced structures)
       write (lu,'(" calculation=''scf'',")')
       write (lu,'(" tprnfor=.true.,")')
    else
       write (lu,'(" calculation=''vc-relax'',")')
    end if
    write (lu,'("/")')
    write (lu,'("&system")')
    write (lu,'(" ibrav=0,")')
    write (lu,'(" nat=",A,",")') string(c%ncel)
    write (lu,'(" ntyp=",A,",")') string(c%nspc)
    write (lu,'(" ecutwfc=60.0,")')
    write (lu,'(" ecutrho=600.0,")')
    write (lu,'(" xdm=.true.,")')
    write (lu,'("/")')
    write (lu,'("&electrons"/" conv_thr = 1d-8,"/"/")')
    if (.not.forces_) then
       write (lu,'("&ions"/"/")')
       write (lu,'("&cell"/"/")')
    end if
    write (lu,'("ATOMIC_SPECIES")')
    do i = 1, c%nspc
       write (lu,'(A," ",F12.6," ",A,".UPF")') trim(c%spc(i)%name), atmass(c%spc(i)%z), trim(lower(c%spc(i)%name))
    end do
    write (lu,'(/"ATOMIC_POSITIONS crystal")')
    do i = 1, c%ncel
       write (lu,'(A,3(" ",F13.8," "))') trim(c%spc(c%atcel(i)%is)%name), c%atcel(i)%x
    end do

    call c%get_kpoints(rk,nk)
    write (lu,'(/"K_POINTS automatic"/3(A," ")," 1 1 1"/)') (string(nk(i)),i=1,3)

    write (lu,'("CELL_PARAMETERS bohr")')
    do i = 1, 3
       write (lu,'(3(F18.12," "))') c%m_x2c(:,i)
    end do
    call fclose(lu)

  end subroutine write_espresso

  !> Write a VASP POSCAR file. If verbose, write the atom sequence
  !> to the output. If append, append to an existing file.
  module subroutine write_vasp(c,file,verbose,append,ti)
    use tools_io, only: fopen_write, fopen_append, string, uout, fclose, nameguess
    use param, only: bohrtoa
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    logical, intent(in) :: verbose
    logical, intent(in), optional :: append
    type(thread_info), intent(in), optional :: ti

    character(len=:), allocatable :: lbl1, lbl2, aux, auxname
    integer :: i, j, lu, ntyp
    logical :: append_, ok

    ! whether to append
    append_ = .false.
    if (present(append)) append_ = append

    ! Cell
    if (append_) then
       inquire(file=file,exist=ok)
       if (ok) then
          lu = fopen_append(file,ti=ti)
       else
          lu = fopen_write(file,ti=ti)
       end if
    else
       lu = fopen_write(file,ti=ti)
    end if
    write (lu,'("critic2 | ",A)') c%origin_label()
    write (lu,'("1.0")')
    do i = 1, 3
       write (lu,'(3(F15.10," "))') c%m_x2c(:,i) * bohrtoa
    end do

    ! Number of atoms per type and Direct
    lbl1 = ""
    lbl2 = ""
    do i = 1, c%nspc
       ntyp = 0
       do j = 1, c%ncel
          if (c%atcel(j)%is == i) ntyp = ntyp + 1
       end do
       aux = lbl1 // " " // string(ntyp)
       lbl1 = aux
       auxname = lbl2 // " " // trim(nameguess(c%spc(i)%z,.true.))
       lbl2 = auxname
    end do
    write (lu,'(A)') lbl2
    write (lu,'(A)') lbl1
    write (lu,'("Direct")')

    ! Atomic positions
    do i = 1, c%nspc
       do j = 1, c%ncel
          if (c%atcel(j)%is == i) then
             write (lu,'(3(F13.8," "))') c%atcel(j)%x
          end if
       end do
    end do
    call fclose(lu)

    if (verbose) &
       write (uout,'("+ Atom type sequence: ",999(A," "))') (string(c%spc(j)%name),j=1,c%nspc)

  end subroutine write_vasp

  !> Write an abinit input template
  module subroutine write_abinit(c,file,ti)
    use tools_io, only: fopen_write, string, fclose
    use tools_math, only: cellpar_from_metric
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti

    character(len=:), allocatable :: lbl1, aux
    integer :: ntyp
    real*8 :: aap(3), bbp(3), gpq(3,3)
    integer :: i, j, lu

    ! Find the lengths and angles of the cell
    gpq = matmul(transpose(c%m_x2c),c%m_x2c)
    call cellpar_from_metric(gpq,aap,bbp)

    ! Write input
    lu = fopen_write(file,ti=ti)
    write (lu,'("acell ",3(F14.10," "))') aap
    write (lu,'("angdeg ",3(F14.10," "))') bbp
    write (lu,'("ntypat ",I3)') c%nspc

    lbl1 = ""
    do i = 1, c%nspc
       aux = lbl1 // " " // string(c%spc(i)%z)
       lbl1 = aux
    end do
    write (lu,'("znucl ",A)') lbl1
    write (lu,'("natom ",I5)') c%ncel

    lbl1 = ""
    do i = 1, c%nspc
       ntyp = 0
       do j = 1, c%ncel
          if (c%atcel(j)%is == i) ntyp = ntyp + 1
       end do
       aux = lbl1 // " " // string(ntyp) // "*" // string(i)
       lbl1 = aux
    end do
    write (lu,'("typat ",A)') lbl1

    write (lu,'("xred ")')
    do i = 1, c%nspc
       do j = 1, c%ncel
          if (c%atcel(j)%is == i) then
             write (lu,'(" ",3(F15.10," "))') c%atcel(j)%x
          end if
       end do
    end do
    write (lu,*)

    ! template for the rest
    write (lu,'("#Definition of the planewave basis set")')
    write (lu,'("ecut 15")')
    write (lu,'("")')
    write (lu,'("# k-grid")')
    write (lu,'("kptopt 1")')
    write (lu,'("nshiftk 4")')
    write (lu,'("shiftk  0.5 0.5 0.5  ")')
    write (lu,'("        0.5 0.0 0.0")')
    write (lu,'("        0.0 0.5 0.0")')
    write (lu,'("        0.0 0.0 0.5")')
    write (lu,'("ngkpt   1 1 1")')
    write (lu,'("")')
    write (lu,'("#Definition of the SCF procedure")')
    write (lu,'("nstep  20      ")')
    write (lu,'("toldfe 1.0d-10")')
    write (lu,'("diemac 12.0   ")')
    call fclose(lu)

  end subroutine write_abinit

  !> Write an elk input template
  module subroutine write_elk(c,file,ti)
    use tools_io, only: fopen_write, fclose
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti

    integer :: ntyp
    integer :: i, j, lu

    ! Write input
    lu = fopen_write(file,ti=ti)
    write (lu,'("tasks"/,"0"/)')
    write (lu,'("xctype"/,"20"/)')
    write (lu,'("avec")')
    do i = 1, 3
       write (lu,'("  ",3(F15.10," "))') c%m_x2c(:,i)
    end do
    write (lu,*)

    write (lu,'("sppath"/,"''./''"/)')

    write (lu,'("atoms")')
    write (lu,'("  ",I4)') c%nspc
    do i = 1, c%nspc
       write (lu,'("  ","''",A,".in''")') trim(c%spc(i)%name)
       ntyp = 0
       do j = 1, c%ncel
          if (c%atcel(j)%is == i) ntyp = ntyp + 1
       end do
       write (lu,'("  ",I3)') ntyp
       do j = 1, c%ncel
          if (c%atcel(j)%is == i) then
             write (lu,'("  ",3(F14.10," "),"0.0 0.0 0.0")') c%atcel(j)%x
          end if
       end do
    end do
    write (lu,*)

    write (lu,'("ngridk"/,"  4 4 4"/)')
    write (lu,'("rgkmax"/,"  7.0"/)')
    write (lu,'("highq"/,"  .true."/)')
    call fclose(lu)

  end subroutine write_elk

  !> Write a Gaussian template input (periodic).
  module subroutine write_gaussian(c,file,ti)
    use tools_io, only: fopen_write, string, nameguess, ioj_left, fclose
    use param, only: bohrtoa
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti

    character(len=:), allocatable :: wroot
    integer :: lu, i, j

    wroot = file(:index(file,'.',.true.)-1)

    lu = fopen_write(file,ti=ti)
    write (lu,'("%chk=",A,".chk")') wroot
    write (lu,'("%nprocs=8")')
    write (lu,'("%mem=2GB")')
    write (lu,'("#p pbepbe/sto-3g int(grid=ultrafine) pop=regular fmm=(print)")')
    write (lu,'("   iop1=timestamp iop(5/13=1,5/33=1,5/181=10,5/184=186)")')
    write (lu,'("   scf=(novaracc,noincfock,tight)")')
    write (lu,*)
    write (lu,'("title")')
    write (lu,*)
    write (lu,'("0 1")')
    do i = 1, c%ncel
       write (lu,'(99(A," "))') string(nameguess(c%spc(c%atcel(i)%is)%z,.true.),2,ioj_left),&
          (string(c%atcel(i)%r(j)*bohrtoa,'f',14,8,ioj_left),j=1,3)
    end do
    do i = 1, 3
       write (lu,'(99(A," "))') string("Tv",2,ioj_left),&
          (string(c%m_x2c(j,i)*bohrtoa,'f',14,8,ioj_left),j=1,3)
    end do
    write (lu,*)

    call fclose(lu)

  end subroutine write_gaussian

  !> Write a tessel input template
  module subroutine write_tessel(c,file,ti)
    use global, only: fileroot
    use tools_io, only: fopen_write, fclose
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti

    integer :: lu, i

    lu = fopen_write(file,ti=ti)

    write (lu,'("set camangle 75 -10 45")')
    write (lu,'("set background background {color rgb <1,1,1>}")')
    write (lu,'("set use_planes .false.")')
    write (lu,'("set ball_texture finish{specular 0.2 roughness 0.1 reflection 0.1}")')
    write (lu,'("set equalscale noscale")')
    write (lu,'("molecule")')
    write (lu,'("  crystal")')
    write (lu,'("    symmatrix seitz")')
    do i = 1, c%ncv
       write (lu,'("     ",A,3(F15.12," "))') "cen ",c%cen(:,i)
    end do
    write (lu,'("     ","#")')
    do i = 1, c%neqv
       write (lu,'("     ",3(F5.2," "),F15.12)') c%rotm(1,:,i)
       write (lu,'("     ",3(F5.2," "),F15.12)') c%rotm(2,:,i)
       write (lu,'("     ",3(F5.2," "),F15.12)') c%rotm(3,:,i)
       write (lu,'("     ","#")')
    end do
    write (lu,'("     ","endsymmatrix")')
    write (lu,'("     ",A,6(F12.8," "))') "cell", c%aa, c%bb
    write (lu,'("     ","crystalbox  -2.30 -2.30 -2.30 2.30 2.30 2.30")')
    write (lu,'("     ",A,6(F6.3," "))') "clippingbox ",-0.02,-0.02,-0.02,+1.02,+1.02,+1.02
    do i = 1, c%nneq
       write (lu,'("     ","neq ",3(F12.8," "),A10)') c%at(i)%x, trim(c%spc(c%at(i)%is)%name)
    end do
    write (lu,'("  endcrystal")')
    write (lu,'(A)') "  unitcell radius 0.01 rgb 1.0 0.5 0.5 many"
    write (lu,'("  molmotif allmaincell jmol")')
    write (lu,'("  off ",A,".off")') trim(adjustl(fileroot))
    write (lu,'("  vrml ",A,".wrl")') trim(adjustl(fileroot))
    write (lu,'("  povray ",A,".pov")') trim(adjustl(fileroot))
    write (lu,'("endmolecule")')
    write (lu,'("# run povray -D -UV +I",A,".pov +O",A,".png +W2000 +H2000 +A")') &
       trim(adjustl(fileroot)), trim(adjustl(fileroot))
    write (lu,'("end")')

    call fclose(lu)

  end subroutine write_tessel

  !> Write a critic2 input template
  module subroutine write_critic(c,file,ti)
    use tools_io, only: fopen_write, fclose, string
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti

    integer :: lu, i, j

    lu = fopen_write(file,ti=ti)

    write (lu,'("crystal")')
    write (lu,'("  cell ",6(A," "))') (string(c%aa(i),'f',decimal=10),i=1,3),&
       (string(c%bb(i),'f',decimal=6),i=1,3)
    do i = 1, c%ncel
       write (lu,'("  neq ",3(A," "),A)') (string(c%atcel(i)%x(j),'f',decimal=10),j=1,3),&
          string(c%spc(c%atcel(i)%is)%name)
    end do
    write (lu,'("endcrystal")')
    write (lu,'("end")')
    call fclose(lu)

  end subroutine write_critic

  !> Write a simple cif file (filename = file) with the c crystal
  !> structure. If usesym0, write symmetry to the cif file; otherwise
  !> use P1.
  module subroutine write_cif(c,file,usesym0,ti)
    use global, only: fileroot, testing
    use tools_io, only: fopen_write, fclose, string, nameguess, deblank, nameguess,&
       ferror, ioj_left
    use param, only: bohrtoa, maxzat
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    logical, intent(in) :: usesym0
    type(thread_info), intent(in), optional :: ti

    integer :: i, j, k, iz, lu, idx, gcdz
    logical :: ismix
    character(len=mlen), allocatable :: strfin(:)
    character*2 :: sym
    character*3 :: schpg
    character(len=:), allocatable :: str
    integer :: holo, laue
    logical :: usesym
    integer :: datvalues(8)
    integer, allocatable :: atc(:,:), addlabel(:), spcuse(:)
    real*8, allocatable :: atcf(:), rnis(:)

    ! Hill order for chemical formula. First C, then H, then all the other
    ! elements in alphabetical order.
    integer, parameter :: hillord(maxzat) = &
       (/6,1,89,47,13,95,18,33,85,79,5,56,4,107,83,97,35,20,48,58,98,17,&
       96,112,27,24,55,29,105,110,66,68,99,63,9,26,114,100,87,31,64,32,2,72,80,&
       67,108,53,49,77,19,36,57,3,103,71,116,115,101,12,25,42,109,7,11,41,60,10,&
       113,28,102,93,8,118,76,15,91,82,46,61,84,59,78,94,88,37,75,104,111,45,86,&
       44,16,51,21,34,106,14,62,50,38,73,65,43,52,90,22,81,69,117,92,23,74,54,&
       39,70,30,40/)

    ! use symmetry?
    usesym = usesym0 .and. c%spgavail

    ! open output file
    lu = fopen_write(file,ti=ti)

    ! header (date and time mucks up testing)
    write (lu,'("data_",A)') string(deblank(fileroot))
    write (lu,'("_audit_creation_method ''critic2''")')
    if (.not.testing) then
       call date_and_time(values=datvalues)
       write (lu,'("_audit_creation_date ",A,"-",A,"-",A)') &
          (string(datvalues(i)),i=1,3)
    end if

    ! formula (Hill order) and formula units Z, written to str + gcdz below
    if (.not.c%haveocc) then
       ! formula: count the atoms of each element in the cell, and divide
       ! by the number of formula units to get the formula unit
       allocate(atc(maxzat,1))
       atc = 0
       do i = 1, c%nmol
          do j = 1, c%mol(i)%nat
             if (c%mol(i)%spc(c%mol(i)%at(j)%is)%z > 0 .and. c%mol(i)%spc(c%mol(i)%at(j)%is)%z <= maxzat) then
                atc(c%mol(i)%spc(c%mol(i)%at(j)%is)%z,1) = atc(c%mol(i)%spc(c%mol(i)%at(j)%is)%z,1) + 1
             end if
          end do
       end do
       gcdz = c%formula_units()
       atc(:,1) = atc(:,1) / gcdz

       ! formula: build the molecular formula/formula unit
       str = ""
       do i = 1, maxzat
          idx = hillord(i)
          if (atc(idx,1) > 0) then
             sym = nameguess(idx,.true.)
             if (atc(idx,1) > 1) then
                str = str // trim(sym) // string(atc(idx,1)) // " "
             else
                str = str // trim(sym) //  " "
             end if
          end if
       end do
       str = trim(str)
       deallocate(atc)
    else
       ! occupancy-weighted formula (per element, Hill order). Reduce by the
       ! gcd of the counts when they are all (near-)integer; otherwise report
       ! the whole-cell fractional composition with Z = 1.
       call c%composition(rnis)
       allocate(atcf(maxzat))
       atcf = 0d0
       do i = 1, c%nspc
          iz = c%spc(i)%z
          if (iz > 0 .and. iz <= maxzat) atcf(iz) = atcf(iz) + rnis(i)
       end do
       gcdz = c%formula_units()
       str = ""
       do i = 1, maxzat
          idx = hillord(i)
          if (atcf(idx) < 1d-10) cycle
          sym = nameguess(idx,.true.)
          str = str // trim(sym) // trim(fmtcount(atcf(idx)/gcdz,.true.)) // " "
       end do
       str = trim(str)
       deallocate(atcf)
    end if
    write (lu,'("_chemical_formula_sum ''",A,"''")') str
    write (lu,'("_cell_formula_units_Z ",A)') string(gcdz)

    ! cell dimensions
    write (lu,'("_cell_length_a ",F20.10)') c%aa(1)*bohrtoa
    write (lu,'("_cell_length_b ",F20.10)') c%aa(2)*bohrtoa
    write (lu,'("_cell_length_c ",F20.10)') c%aa(3)*bohrtoa
    write (lu,'("_cell_angle_alpha ",F14.4)') c%bb(1)
    write (lu,'("_cell_angle_beta ",F14.4)') c%bb(2)
    write (lu,'("_cell_angle_gamma ",F14.4)') c%bb(3)
    write (lu,'("_cell_volume ",F20.6)') c%omega * bohrtoa**3

    if (usesym) then
       allocate(strfin(c%neqv*c%ncv))
       call c%struct_report_symxyz(strfin)
       do i = 1, c%neqv*c%ncv
          if (index(strfin(i),"not found") > 0) then
             usesym = .false.
             exit
          end if
       end do
    end if

    ! write the symmetry, if applicable
    if (usesym) then
       call pointgroup_info(c%spg%pointgroup_symbol,schpg,holo,laue)
       write (lu,'("_space_group_crystal_system ",A)') string(holo_string(holo))
       write (lu,'("_space_group_IT_number ",A)') string(c%spg%spacegroup_number)
       write (lu,'("_space_group_name_H-M_alt ''",A,"''")') string(c%spg%international_symbol)
       write (lu,'("_space_group_name_Hall ''",A,"''")') string(c%spg%hall_symbol)

       write (lu,'("loop_")')
       write (lu,'("_symmetry_equiv_pos_site_id")')
       write (lu,'("_symmetry_equiv_pos_as_xyz")')
       do i = 1, c%neqv*c%ncv
          write (lu,'(" ",A," ''",A,"''")') string(i), string(strfin(i))
       end do
    else
       write (lu,'("_space_group_crystal_system triclinic")')
       write (lu,'("_space_group_IT_number 1")')
       write (lu,'("_space_group_name_H-M_alt ''P 1''")')
       write (lu,'("_space_group_name_Hall ''P 1''")')

       write (lu,'("loop_")')
       write (lu,'("_symmetry_equiv_pos_site_id")')
       write (lu,'("_symmetry_equiv_pos_as_xyz")')
       write (lu,'(" 1 ''x,y,z''")')
    end if
    if (allocated(strfin)) deallocate(strfin)

    ! calculate additional label for atom_site_label
    allocate(spcuse(c%nspc))
    spcuse = 0
    if (usesym) then
       allocate(addlabel(c%nneq))
       do i = 1, c%nneq
          spcuse(c%at(i)%is) = spcuse(c%at(i)%is) + 1
          addlabel(i) = spcuse(c%at(i)%is)
       end do
    else
       allocate(addlabel(c%ncel))
       do i = 1, c%ncel
          spcuse(c%atcel(i)%is) = spcuse(c%atcel(i)%is) + 1
          addlabel(i) = spcuse(c%atcel(i)%is)
       end do
    end if
    deallocate(spcuse)

    write (lu,'("loop_")')
    write (lu,'("_atom_site_label")')
    write (lu,'("_atom_site_type_symbol")')
    write (lu,'("_atom_site_fract_x")')
    write (lu,'("_atom_site_fract_y")')
    write (lu,'("_atom_site_fract_z")')
    write (lu,'("_atom_site_occupancy")')
    if (usesym) then
       do i = 1, c%nneq
          ismix = .false.
          if (c%haveocc) ismix = (c%at(i)%mix%nocc >= 2)
          if (ismix) then
             do k = 1, c%at(i)%mix%nocc
                iz = c%at(i)%mix%is(k)
                call wline(trim(c%spc(iz)%name) // string(i) // "_" // string(k),&
                   iz,c%at(i)%x,c%at(i)%mix%occ(k))
             end do
          else
             call wline(trim(c%at(i)%name) // string(addlabel(i)),c%at(i)%is,&
                c%at(i)%x,c%at(i)%occ)
          end if
       end do
    else
       do i = 1, c%ncel
          idx = c%atcel(i)%idx
          ismix = .false.
          if (c%haveocc) ismix = (c%at(idx)%mix%nocc >= 2)
          if (ismix) then
             do k = 1, c%at(idx)%mix%nocc
                iz = c%at(idx)%mix%is(k)
                call wline(trim(c%spc(iz)%name) // string(i) // "_" // string(k),&
                   iz,c%atcel(i)%x,c%at(idx)%mix%occ(k))
             end do
          else
             call wline(trim(c%at(idx)%name) // string(addlabel(i)),c%atcel(i)%is,&
                c%atcel(i)%x,c%at(idx)%occ)
          end if
       end do
    end if
    deallocate(addlabel)
    call fclose(lu)

  contains
    ! write one _atom_site line: label, type symbol, fractional coords, occupancy
    subroutine wline(lbl,iz,x,occ)
      character(len=*), intent(in) :: lbl
      integer, intent(in) :: iz
      real*8, intent(in) :: x(3)
      real*8, intent(in) :: occ

      integer :: jj

      write (lu,'(6(A," "))') string(lbl,5,ioj_left),&
         string(nameguess(c%spc(iz)%z,.true.),5,ioj_left),&
         (string(x(jj),'f',decimal=14),jj=1,3),&
         string(occ,'f',decimal=4)
    end subroutine wline

  end subroutine write_cif

  !> Write a simple d12 file
  module subroutine write_d12(c,file,dosym,doexternal,ti,errmsg)
    use tools_io, only: fopen_write, fclose, string, ferror, faterr
    use param, only: bohrtoa
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    logical, intent(in) :: dosym
    logical, intent(in) :: doexternal
    type(thread_info), intent(in), optional :: ti
    character(len=:), allocatable, intent(inout), optional :: errmsg

    character(len=:), allocatable :: file34, errstd
    character(len=3) :: schpg
    integer :: lu, holo, laue
    integer :: i, j, k, l, num, idang
    real*8 :: x(3)
    real*8 :: dum(3,3)
    logical :: need34
    type(crystal) :: caux

    ! the standard cell, if the symmetry is written
    if (.not.c%ismolecule .and. .not.doexternal .and. dosym) then
       caux = c
       dum = caux%cell_standard(.false.,.false.,.true.,errmsg=errstd)
       if (len_trim(errstd) > 0) then
          if (present(errmsg)) then
             errmsg = errstd
             return
          end if
          call ferror('write_d12',errstd,faterr)
       end if
    end if

    need34 = .false.
    lu = fopen_write(file,ti=ti)
    write (lu,'("Title")')
    if (c%ismolecule) then
       write (lu,'("MOLECULE")')
       write (lu,'("1")')
       write (lu,'(A)') string(c%ncel)
       do i = 1, c%ncel
          write (lu,'(4(A," "))') string(c%spc(c%atcel(i)%is)%z), &
             (string((c%atcel(i)%r(j)+c%molx0(j))*bohrtoa,'f',15,8),j=1,3)
       end do
    elseif (doexternal) then
       write (lu,'("EXTERNAL")')
       need34 = .true.
    elseif (.not.dosym) then
       write (lu,'("CRYSTAL")')
       write (lu,'("0 0 0")')
       write (lu,'("1")')
       write (lu,'(6(A," "))') (string(c%aa(i)*bohrtoa,'f',15,8),i=1,3), (string(c%bb(j),'f',15,8),j=1,3)
       write (lu,'(A)') string(c%ncel)
       do i = 1, c%ncel
          write (lu,'(4(A," "))') string(c%spc(c%atcel(i)%is)%z), (string(c%atcel(i)%x(j),'f',15,8),j=1,3)
       end do
    else
       write (lu,'("CRYSTAL")')
       write (lu,'("0 0 0")')
       num = caux%spg%spacegroup_number
       write (lu,'(A)') string(num)
       if (num <= 2) then ! triclinic
          write (lu,'(6(A," "))') (string(caux%aa(i)*bohrtoa,'f',15,8),i=1,3), (string(caux%bb(j),'f',15,8),j=1,3)
       elseif (num <= 15) then ! monoclinic
          idang = maxloc(abs(caux%bb - 90d0),1)
          write (lu,'(6(A," "))') (string(caux%aa(i)*bohrtoa,'f',15,8),i=1,3), string(caux%bb(idang),'f',15,8)
       elseif (num <= 74) then ! orthorhombic
          write (lu,'(6(A," "))') (string(caux%aa(i)*bohrtoa,'f',15,8),i=1,3)
       elseif (num <= 142) then ! tetragonal
          write (lu,'(6(A," "))') string(caux%aa(1)*bohrtoa,'f',15,8), string(caux%aa(3)*bohrtoa,'f',15,8)
       elseif (num <= 167) then ! trigonal
          write (lu,'(6(A," "))') string(caux%aa(1)*bohrtoa,'f',15,8), string(caux%aa(3)*bohrtoa,'f',15,8)
       elseif (num <= 194) then ! hexagonal
          write (lu,'(6(A," "))') string(caux%aa(1)*bohrtoa,'f',15,8), string(caux%aa(3)*bohrtoa,'f',15,8)
       else ! cubic
          write (lu,'(6(A," "))') string(caux%aa(1)*bohrtoa,'f',15,8)
       end if
       write (lu,'(A)') string(caux%nneq)
       do i = 1, caux%nneq
          write (lu,'(4(A," "))') string(caux%spc(caux%at(i)%is)%z), (string(caux%at(i)%x(j),'f',15,8),j=1,3)
       end do
    end if
    write (lu,'("TESTGEOM")')
    write (lu,'("END")')
    write (lu,'("END")')
    write (lu,'("END")')
    call fclose(lu)

    if (need34) then
       file34 = file(:index(file,'.',.true.)-1) // ".fort.34"
       lu = fopen_write(file34,errstop=.not.present(errmsg),ti=ti)
       if (lu < 0) then
          errmsg = "Could not open file for writing: " // file34
          return
       end if

       ! for a crystal, if symmetry is available
       ! header: dimensionality, centring type, and crystal holohedry
       call pointgroup_info(c%spg%pointgroup_symbol,schpg,holo,laue)
       write (lu,'("3 1 ",A)') string(holo-1)
       do i = 1, 3
          write (lu,'(3(A," "))') (string(c%m_x2c(j,i)*bohrtoa,'f',decimal=10),j=1,3)
       end do

       ! symmetry operations
       write (lu,'(A)') string(c%neqv*c%ncv)
       do i = 1, c%neqv
          do j = 1, c%ncv
             dum = transpose(matmul(matmul(c%m_x2c,c%rotm(1:3,1:3,i)),c%m_c2x))
             do k = 1, 3
                write (lu,'(3(" ",E19.12))') (dum(l,k),l=1,3)
             end do
             x = c%rotm(:,4,i)+c%cen(:,j)
             x = c%x2c(x)
             write (lu,'(3(" ",E19.12))') (x(l)*bohrtoa,l=1,3)
          end do
       end do

       ! atoms
       write (lu,'(A)') string(c%nneq)
       do i = 1, c%nneq
          write (lu,'(4(A," "))') string(c%spc(c%at(i)%is)%z), (string(c%at(i)%r(l)*bohrtoa,'f',decimal=10),l=1,3)
       end do

       call fclose(lu)
    end if

  end subroutine write_d12

  !> Write a shelx res file (filename = file) with the c crystal
  !> structure. If usesym0, write symmetry to the cif file; otherwise
  !> use P1. dosym = 0 (do not use symmetry), 1 (use symmetry), or
  !> -1 (use symmetry only if possible, do not emit warnings)
  module subroutine write_res(c,file,dosym,ti)
    use tools_io, only: fopen_write, fclose, string, ferror, warning, nameguess
    use tools_math, only: det3
    use param, only: bohrtoa, eye
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    integer, intent(in) :: dosym
    type(thread_info), intent(in), optional :: ti

    integer :: i, j, lu, ilatt
    character(len=mlen), allocatable :: strfin(:)
    character(len=:), allocatable :: str
    logical :: usesym, ok3(3), ok2(2)
    real*8 :: dd

    real*8, parameter :: cen_i(3)  = (/0.5d0,0.5d0,0.5d0/)
    real*8, parameter :: cen_a(3)  = (/0.0d0,0.5d0,0.5d0/)
    real*8, parameter :: cen_b(3)  = (/0.5d0,0.0d0,0.5d0/)
    real*8, parameter :: cen_c(3)  = (/0.5d0,0.5d0,0.0d0/)
    real*8, parameter :: cen_r1(3) = (/2d0,1d0,1d0/) / 3d0
    real*8, parameter :: cen_r2(3) = (/1d0,2d0,2d0/) / 3d0
    real*8, parameter :: eps = 1d-5

    ! use symmetry?
    usesym = (dosym==1 .or. dosym==-1) .and. c%spgavail

10  continue

    ! open output file
    lu = fopen_write(file,ti=ti)

    ! header
    write (lu,'("TITL critic2 | ",A)') c%origin_label()
    write (lu,'("CELL 0.71073 ",6(A," "))') (string(c%aa(i)*bohrtoa,'f',12,8),i=1,3), &
       (string(c%bb(j),'f',10,6),j=1,3)
    write (lu,'("ZERR ",A," 0.0001 0.0001 0.0001 0.0001 0.0001 0.0001")') string(c%formula_units())
    if (usesym) then
       ! identify lattice type
       ilatt = 0
       if (c%ncv == 1) then
          ilatt = -1 ! P
       elseif (c%ncv == 2) then
          if (all(abs(c%cen(:,2) - cen_i - nint(c%cen(:,2) - cen_i)) < eps)) then
             ilatt = -2 ! I
          elseif (all(abs(c%cen(:,2) - cen_a - nint(c%cen(:,2) - cen_a)) < eps)) then
             ilatt = -5 ! A
          elseif (all(abs(c%cen(:,2) - cen_b - nint(c%cen(:,2) - cen_b)) < eps)) then
             ilatt = -6 ! B
          elseif (all(abs(c%cen(:,2) - cen_c - nint(c%cen(:,2) - cen_c)) < eps)) then
             ilatt = -7 ! C
          end if
       elseif (c%ncv == 3) then
          ok2 = .false.
          do i = 2, c%ncv
             if (.not.ok2(1)) ok2(1) = all(abs(c%cen(:,i) - cen_r1 - nint(c%cen(:,i) - cen_r1)) < eps)
             if (.not.ok2(2)) ok2(2) = all(abs(c%cen(:,i) - cen_r2 - nint(c%cen(:,i) - cen_r2)) < eps)
          end do
          if (all(ok2)) ilatt = -3
       elseif (c%ncv == 4) then
          ok3 = .false.
          do i = 2, c%ncv
             if (.not.ok3(1)) ok3(1) = all(abs(c%cen(:,i) - cen_a - nint(c%cen(:,i) - cen_a)) < eps)
             if (.not.ok3(2)) ok3(2) = all(abs(c%cen(:,i) - cen_b - nint(c%cen(:,i) - cen_b)) < eps)
             if (.not.ok3(3)) ok3(3) = all(abs(c%cen(:,i) - cen_c - nint(c%cen(:,i) - cen_c)) < eps)
          end do
          if (all(ok3)) ilatt = -4
       end if
       if (ilatt == 0) then
          if (dosym == 1) &
             call ferror('write_res','unknown set of centering vectors',warning)
          usesym = .false.
          call fclose(lu)
          goto 10
       end if

       ! identify centrosymmetry
       do i = 1, c%neqv
          if (all(abs(c%rotm(1:3,1:3,i) + eye) < eps) .and. all(abs(c%rotm(1:3,4,i)) < eps)) then
             ilatt = -ilatt
             exit
          end if
       end do
    else
       ilatt = -1
    end if
    write (lu,'("LATT ",A)') string(ilatt)

    if (usesym) then
       allocate(strfin(c%neqv*c%ncv))
       call c%struct_report_symxyz(strfin)
       do i = 2, c%neqv ! skip the identity
          dd = det3(c%rotm(1:3,1:3,i))
          if (dd > 0d0 .or. ilatt < 0) then
             if (index(strfin(i),"not found") > 0) then
                if (dosym == 1) &
                   call ferror('write_res','unknown set of centering vectors',warning)
                usesym = .false.
                call fclose(lu)
                goto 10
             end if
             write (lu,'("SYMM ",A)') trim(strfin(i))
          end if
       end do
    end if

    ! atomic species
    write (lu,'("SFAC ",999(A," "))') (trim(nameguess(c%spc(i)%z,.true.)),i=1,c%nspc)

    ! number of atoms of each type
    str = ""
    do i = 1, c%nspc
       str = str // " " // string(count(c%atcel(:)%is == i))
    end do
    write (lu,'("UNIT ",A)') str
    write (lu,'("FVAR 1.00")')

    ! list of atoms
    if (usesym) then
       do i = 1, c%nneq
          write (lu,'(999(A," "))') trim(c%at(i)%name) // string(i), string(c%at(i)%is), &
             (string(c%at(i)%x(j),'f',12,8),j=1,3), string(real(c%at(i)%mult,8)/(c%neqv*c%ncv),'f',12,8), &
             "0.05"
       end do
    else
       do i = 1, c%ncel
          write (lu,'(999(A," "))') trim(c%at(c%atcel(i)%idx)%name) // string(i), string(c%atcel(i)%is), &
             (string(c%atcel(i)%x(j),'f',12,8),j=1,3), "1.0", "0.05"
       end do
    end if

    ! close the file
    write (lu,'("END")')
    call fclose(lu)

  end subroutine write_res

  !> Write an escher octave script
  module subroutine write_escher(c,file,ti)
    use global, only: fileroot
    use tools_io, only: fopen_write, string, fclose
    use param, only: pi
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti

    character(len=:), allocatable :: lbl1, aux
    integer :: lu, i, n

    lu = fopen_write(file,ti=ti)

    ! count number of atoms per type
    write (lu,'("cr = struct();")')
    write (lu,'("cr.name = """,A,""";")') trim(adjustl(fileroot))
    write (lu,'("cr.a = [",1p,3(E22.14," "),"];")') c%aa
    write (lu,'("cr.b = [",1p,3(E22.14," "),"];")') c%bb * pi / 180d0
    write (lu,'("cr.nat = ",I6,";")') c%ncel
    write (lu,'("cr.ntyp = ",I6,";")') c%nspc
    write (lu,'("cr.r = [")')
    do i = 1, 3
       write (lu,'("  ",1p,3(E22.14," "))') c%m_x2c(:,i)
    end do
    write (lu,'("  ","];")')
    write (lu,'("cr.g = [")')
    do i = 1, 3
       write (lu,'("  ",1p,3(E22.14," "))') c%gtensor(:,i)
    end do
    write (lu,'("  ","];")')
    write (lu,'("cr.omega = ",1p,E22.14,";")') c%omega

    lbl1 = "cr.ztyp = ["
    do i = 1, c%nspc
       aux = lbl1 // " " // string(c%spc(i)%z)
       lbl1 = aux
    end do
    aux = lbl1 // "];"
    lbl1 = aux
    write (lu,'(A)') lbl1

    lbl1 = "cr.attyp = {"
    do i = 1, c%nspc
       if (i > 1) then
          aux = lbl1 // ","
          lbl1 = aux
       end if
       aux = lbl1 // '"' // string(c%spc(i)%name) // '"'
       lbl1 = aux
    end do
    aux = lbl1 // "};"
    lbl1 = aux
    write (lu,'(A)') lbl1

    lbl1 = "cr.typ = ["
    do i = 1, c%ncel
       aux = lbl1 // " " // string(c%atcel(i)%is)
       lbl1 = aux
    end do
    aux = lbl1 // "];"
    lbl1 = aux
    write (lu,'(A)') lbl1

    write (lu,'("cr.x = [")')
    n = 0
    do i = 1, c%ncel
       write (lu,'("  ",1p,3(E22.14," "))') c%atcel(i)%x
    end do
    write (lu,'("  ];")')

    call fclose(lu)

  end subroutine write_escher

  !> Write a db file for the dcp automatic input generator
  module subroutine write_db(c,file,ti)
    use tools_io, only: fopen_write, string, fclose, nameguess
    use param, only: bohrtoa
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti

    integer :: lu, i, j

    lu = fopen_write(file,ti=ti)
    write (lu,'("type crystal_energy")')
    write (lu,'("kpts 4")')
    write (lu,'("crys")')
    write (lu,'(6(A," "))') (string(c%aa(i)*bohrtoa,'f',18,10),i=1,3), (string(c%bb(i),'f',18,10),i=1,3)
    do i = 1, c%ncel
       write (lu,'(A," ",1p,3(A," "))') string(nameguess(c%spc(c%atcel(i)%is)%z,.true.)), &
          (string(c%atcel(i)%x(j),'f',18,10),j=1,3)
    end do
    write (lu,'("end")')
    call fclose(lu)

  end subroutine write_db

  !> Write a gulp input script
  module subroutine write_gulp(c,file,ti)
    use tools_io, only: fopen_write, nameguess, fclose, string
    use param, only: bohrtoa
    class(crystal), intent(inout) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti

    integer :: lu, i, j, is, ityp
    logical :: shared
    character(len=6), allocatable :: label(:)
    real*8 :: x(3)

    ! GULP-compatible species labels: symbol plus type number if needed
    allocate(label(c%nspc))
    do is = 1, c%nspc
       shared = .false.
       ityp = 0
       do j = 1, c%nspc
          if (c%spc(j)%z /= c%spc(is)%z) cycle
          if (j /= is) shared = .true.
          if (j <= is) ityp = ityp + 1
       end do
       label(is) = nameguess(c%spc(is)%z,.true.)
       if (shared) label(is) = trim(label(is)) // string(ityp)
    end do

    lu = fopen_write(file,ti=ti)
    write (lu,'("eem")')
    if (c%ismolecule) then
       write (lu,'("cartesian")')
       do i = 1, c%ncel
          x = (c%atcel(i)%r + c%molx0) * bohrtoa
          write (lu,'(A5," ",3(A," "))') label(c%atcel(i)%is),&
             (string(x(j),'f',15,9),j=1,3)
       end do
    else
       write (lu,'("cell ",6(A," "))') (string(c%aa(j) * bohrtoa,'f',13,9),j=1,3), &
          (string(c%bb(j),'f',10,5),j=1,3)
       write (lu,'("fractional")')
       do i = 1, c%ncel
          write (lu,'(A5," ",3(A," "))') label(c%atcel(i)%is),&
             (string(c%atcel(i)%x(j),'f',15,9),j=1,3)
       end do
    end if
    call fclose(lu)

  end subroutine write_gulp

  !> Write a lammps data file
  module subroutine write_lammps(c,file,ti,errmsg)
    use tools_io, only: fopen_write, ferror, faterr, fclose
    use tools_math, only: m_x2c_from_cellpar
    use param, only: bohrtoa, atmass
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti
    character(len=:), allocatable, intent(inout), optional :: errmsg

    integer :: i, j, l
    integer :: lu
    real*8 :: rnew(3,3)

    ! only orthogonal cells
    if (abs(c%m_x2c(1,2)) > 1d-12 .or. abs(c%m_x2c(1,3)) > 1d-12 .or.&
       abs(c%m_x2c(2,3)) > 1d-12) then
       if (present(errmsg)) then
          errmsg = "Cannot write a LAMMPS data file for a non-orthogonal cell"
          return
       end if
       call ferror ('write_lammps','non-orthogonal cells not implemented',faterr)
    end if

    lu = fopen_write(file,ti=ti)

    ! header
    write (lu,'("LAMMPS data file created by critic2. (experimental)",/)')
    write (lu,'(I9," atoms")') c%ncel
    write (lu,'(I9," atom types")') c%nspc
    write (lu,*)

    ! metrics of the cell --> this needs more testing
    rnew = m_x2c_from_cellpar(c%aa,c%bb)
    write (lu,'(2(F18.10," ")," xlo xhi")') 0d0, c%m_x2c(1,1)*bohrtoa
    write (lu,'(2(F18.10," ")," ylo yhi")') 0d0, c%m_x2c(2,2)*bohrtoa
    write (lu,'(2(F18.10," ")," zlo zhi")') 0d0, c%m_x2c(3,3)*bohrtoa
    write (lu,'(3(F18.10," ")," xy xz yz")') 0d0, 0d0, 0d0
    write (lu,*)

    write (lu,'("Masses"/)')
    do i = 1, c%nspc
       write (lu,'(I3," ",F10.4)') i, atmass(c%spc(i)%z)
    end do
    write (lu,*)

    write (lu,'("Atoms"/)')
    l = 0
    do i = 1, c%nspc
       do j = 1, c%ncel
          if (c%atcel(j)%is /= i) cycle
          l = l + 1
          write (lu,'(I7," ",I3," ",F4.1,3(F15.8," "))') l, i, 0d0, c%atcel(j)%r*bohrtoa
       end do
    end do

    call fclose(lu)

  end subroutine write_lammps

  !> Write a siesta fdf data file
  module subroutine write_siesta_fdf(c,file,ti)
    use tools_io, only: fopen_write, nameguess, lower, fclose
    use param, only: bohrtoa
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti

    integer :: i, j
    integer :: lu

    lu = fopen_write(file,ti=ti)

    ! header
    write (lu,'("# fdf file created by critic2.",/)')
    write (lu,'("SystemName crystal")')
    write (lu,'("SystemLabel crystal")')
    write (lu,*)

    write (lu,'("NumberOfSpecies ",I3)') c%nspc
    write (lu,'("NumberOfAtoms ", I6)') c%ncel
    write (lu,'("%block Chemical_Species_Label")')
    do i = 1, c%nspc
       write (lu,'(I3,I3," ",A2)') i, c%spc(i)%z, lower(nameguess(c%spc(i)%z,.true.))
    end do
    write (lu,'("%endblock Chemical_Species_Label")')
    write (lu,*)

    write (lu,'("LatticeConstant 1.0 ang")')
    write (lu,'("%block LatticeParameters")')
    write (lu,'(3(F16.10," "),3(F16.8," "))') c%aa*bohrtoa, c%bb
    write (lu,'("%endblock LatticeParameters")')
    write (lu,'("AtomicCoordinatesFormat Fractional")')
    write (lu,'("%block AtomicCoordinatesAndAtomicSpecies")')
    do i = 1, c%nspc
       do j = 1, c%ncel
          if (c%atcel(j)%is == i) &
             write (lu,'(3(F18.12," "),I3)') c%atcel(j)%x, i
       end do
    end do
    write (lu,'("%endblock AtomicCoordinatesAndAtomicSpecies")')
    write (lu,*)

    write (lu,'("XC.functional GGA")')
    write (lu,'("XC.authors PBE")')
    write (lu,'("SpinPolarized .false.")')
    write (lu,'("MaxSCFIterations 100")')
    write (lu,'("MeshCutoff 100. Ry")')
    write (lu,'("DM.NumberPulay 3")')
    write (lu,*)

    write (lu,'("PAO.BasisSize DZP")')
    write (lu,*)

    write (lu,'("kgrid_cutoff 10.0 ang")')
    write (lu,*)

    write (lu,'("ElectronicTemperature 5 K")')
    write (lu,*)

    write (lu,'("# options")')
    write (lu,'("LongOutput")')
    write (lu,'("SaveRho")')
    write (lu,'("SaveBaderCharge")')
    write (lu,'("DM.UseSaveDM")')
    write (lu,'("WriteDenchar")')
    write (lu,'("WriteCoorXmol")')

    call fclose(lu)

  end subroutine write_siesta_fdf

  !> Write a siesta STRUCT_IN data file
  module subroutine write_siesta_in(c,file,ti)
    use tools_io, only: fopen_write, uout, nameguess, string, fclose
    use param, only: bohrtoa
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti

    integer :: lu
    real*8 :: r(3,3)
    integer :: i, j, k

    lu = fopen_write(file,ti=ti)

    ! lattice vectors
    r = transpose(c%m_x2c) * bohrtoa
    do i = 1, 3
       write (lu,'(3(F20.12," "))') r(i,:)
    end do

    ! atoms
    write (lu,*) c%ncel
    j = 0
    do i = 1, c%nspc
       do k = 1, c%ncel
          if (c%atcel(k)%is == i) &
             write (lu,'(I3," ",I3," ",3(F20.12," "))') i, c%spc(i)%z, c%atcel(k)%x
       end do
    end do

    call fclose(lu)

    ! Write the chemical species block to standard output
    write (uout,'("%block Chemical_Species_Label")')
    do i = 1, c%nspc
       write (uout,'(3("  ",A))') string(i), string(c%spc(i)%z), &
          string(nameguess(c%spc(i)%z,.true.))
    end do
    write (uout,'("%endblock Chemical_Species_Label")')
    write (uout,*)

  end subroutine write_siesta_in

  !> Write a DFTB+ human-friendly structured data format (hsd) file
  module subroutine write_dftbp_hsd(c,file,ti)
    use tools_io, only: fopen_write, string, nameguess, fclose
    use param, only: maxzat0
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti

    real*8, parameter :: hderiv(maxzat0) = (/&
     -0.1857d0,      0.d0,      0.d0,    0.d0,      0.d0, -0.1492d0,& ! 1:6   (H-C)
     -0.1535d0, -0.1575d0, -0.1623d0,    0.d0, -0.0454d0,   -0.02d0,& ! 7:12  (N-Mg)
          0.d0,      0.d0,   -0.14d0, -0.11d0, -0.0697d0,      0.d0,& ! 13:18 (Al-Ar)
     -0.0339d0, -0.0340d0,      0.d0,    0.d0,      0.d0,      0.d0,& ! 19:24 (K-Cr)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0,   -0.03d0,& ! 25:30 (Mn-Zn)
          0.d0,      0.d0,      0.d0,    0.d0, -0.0573d0,      0.d0,& ! 31:36 (Ga-Kr)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0,      0.d0,& ! 37:42 (Rb-Mo)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0,      0.d0,& ! 43:48 (Tc-Cd)
          0.d0,      0.d0,      0.d0,    0.d0, -0.0433d0,      0.d0,& ! 49:54 (In-Xe)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0,      0.d0,& ! 55:60 (Cs-Nd)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0,      0.d0,& ! 61:66 (Pm-Dy)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0,      0.d0,& ! 67:72 (Ho-Hf)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0,      0.d0,& ! 73:78 (Ta-Pt)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0,      0.d0,& ! 79:84 (Au-Po)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0,      0.d0,& ! 85:90 (At-Th)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0,      0.d0,& ! 91:96 (Pa-Cm)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0,      0.d0,& ! 97:102 (Bk-No)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0,      0.d0,& ! 103:108 (Lr-Hs)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0,      0.d0,& ! 109:114 (Mt-Uuq)
          0.d0,      0.d0,      0.d0,    0.d0,&                       ! 115:118 (Uup-Uuo)
          0.d0,      0.d0,      0.d0,    0.d0,      0.d0/)            ! 119:123

    character*1, parameter :: maxang(maxzat0) = (/&
       "s", "x", "x", "x", "x", "p",& ! 1:6   (H-C)
       "p", "p", "p", "x", "p", "p",& ! 7:12  (N-Mg)
       "x", "x", "d", "d", "d", "x",& ! 13:18 (Al-Ar)
       "p", "p", "x", "x", "x", "x",& ! 19:24 (K-Cr)
       "x", "x", "x", "x", "x", "d",& ! 25:30 (Mn-Zn)
       "x", "x", "x", "x", "d", "x",& ! 31:36 (Ga-Kr)
       "x", "x", "x", "x", "x", "x",& ! 37:42 (Rb-Mo)
       "x", "x", "x", "x", "x", "x",& ! 43:48 (Tc-Cd)
       "x", "x", "x", "x", "d", "x",& ! 49:54 (In-Xe)
       "x", "x", "x", "x", "x", "x",& ! 55:60 (Cs-Nd)
       "x", "x", "x", "x", "x", "x",& ! 61:66 (Pm-Dy)
       "x", "x", "x", "x", "x", "x",& ! 67:72 (Ho-Hf)
       "x", "x", "x", "x", "x", "x",& ! 73:78 (Ta-Pt)
       "x", "x", "x", "x", "x", "x",& ! 79:84 (Au-Po)
       "x", "x", "x", "x", "x", "x",& ! 85:90 (At-Th)
       "x", "x", "x", "x", "x", "x",& ! 91:96 (Pa-Cm)
       "x", "x", "x", "x", "x", "x",& ! 97:102 (Bk-No)
       "x", "x", "x", "x", "x", "x",& ! 103:108 (Lr-Hs)
       "x", "x", "x", "x", "x", "x",& ! 109:114 (Mt-Uuq)
       "x", "x", "x", "x",&           ! 115:118 (Uup-Uuo)
       "x", "x", "x", "x", "x"/)      ! 119:123

    integer :: lu, i

    lu = fopen_write(file,ti=ti)
    write (lu,'("Geometry = GenFormat {")')
    call c%write_dftbp_gen(file,lu,ti=ti)
    write(lu,'("}")')
    write(lu,'("")')
    write(lu,'("Driver = ConjugateGradient {")')
    write(lu,'("       MovedAtoms = 1:-1")')
    write(lu,'("       MaxForceComponent = 1e-5")')
    write(lu,'("       MaxSteps = 3000")')
    write(lu,'("       LatticeOpt = Yes")')
    write(lu,'("       OutputPrefix = ""geo_end""")')
    write(lu,'("}")')
    write(lu,'("")')
    write(lu,'("Hamiltonian = DFTB{")')
    write(lu,'("  ThirdOrderFull = Yes")')
    write(lu,'("  SCC = Yes")')
    write(lu,'("  SCCTolerance = 1e-7")')
    write(lu,'("  MaxSCCIterations = 125")')
    write(lu,'("  MaxAngularMomentum = {")')
    do i = 1, c%nspc
       write (lu,'("    ",A," = ",A)') string(nameguess(c%spc(i)%z,.true.)), &
          string(maxang(c%spc(i)%z))
    end do
    write(lu,'("  }")')
    write(lu,'("  SlaterKosterFiles = Type2FileNames {")')
    write(lu,'("    Prefix = ""xxx""")')
    write(lu,'("    Separator = ""-""")')
    write(lu,'("    Suffix = "".skf""")')
    write(lu,'("    LowerCaseTypeName = No")')
    write(lu,'("  }")')
    if (.not.c%ismolecule) then
       write(lu,'("  KPointsAndWeights = SupercellFolding {")')
       write(lu,'("    4 0 0 ")')
       write(lu,'("    0 4 0")')
       write(lu,'("    0 0 4")')
       write(lu,'("    0.5 0.5 0.5")')
       write(lu,'("  }")')
    end if
    write(lu,'("  DampXH = Yes")')
    write(lu,'("  DampXHExponent = 4.2")')
    write(lu,'("  HubbardDerivs {")')
    do i = 1, c%nspc
       write (lu,'("    ",A," = ",A)') string(nameguess(c%spc(i)%z,.true.)), &
          string(hderiv(c%spc(i)%z),'f',decimal=4)
    end do
    write(lu,'("  }")')
    write(lu,'("}")')
    write(lu,'("")')
    write(lu,'("Options {")')
    write(lu,'("  WriteDetailedXML = Yes")')
    write(lu,'("}")')
    write(lu,'("")')
    write(lu,'("ParserOptions {")')
    write(lu,'("  ParserVersion = 4")')
    write(lu,'("}")')
    write(lu,'("")')
    call fclose(lu)

  end subroutine write_dftbp_hsd

  !> Write a DFTB+ human-friendly gen structure file
  module subroutine write_dftbp_gen(c,file,lu0,ti)
    use tools_io, only: fopen_write, nameguess, string, fclose
    use param, only: bohrtoa
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    integer, intent(in), optional :: lu0
    type(thread_info), intent(in), optional :: ti

    integer :: lu, i, j, k
    real*8 :: r(3,3)
    character(len=:), allocatable :: strtyp, aux

    ! open file
    if (present(lu0)) then
       lu = lu0
    else
       lu = fopen_write(file,ti=ti)
    end if

    ! atom types
    strtyp = ""
    do i = 1, c%nspc
       aux = strtyp // " " // string(nameguess(c%spc(i)%z,.true.))
       strtyp = aux
    end do

    if (c%ismolecule) then
       ! molecule
       write (lu,'(A," C")') string(c%ncel)
       write (lu,'(A)') strtyp

       ! Cartesian coordinates
       do i = 1, c%nspc
          do k = 1, c%ncel
             if (c%atcel(k)%is == i) &
                write (lu,'(99(A," "))') string(k), string(i), &
                (string((c%atcel(k)%r(j)+c%molx0(j))*bohrtoa,'f',20,12),j=1,3)
          end do
       end do
    else
       ! crystal
       write (lu,'(A," F")') string(c%ncel)
       write (lu,'(A)') strtyp

       ! fractional coordinates
       do i = 1, c%nspc
          do k = 1, c%ncel
             if (c%atcel(k)%is == i) &
                write (lu,'(99(A," "))') string(k), string(i), &
                (string(c%atcel(k)%x(j),'f',20,12),j=1,3)
          end do
       end do

       ! lattice vectors
       r = c%m_x2c * bohrtoa
       write (lu,'(3(A," "))') (string(0d0,'f',20,12),j=1,3)
       do i = 1, 3
          write (lu,'(3(A," "))') (string(r(j,i),'f',20,12),j=1,3)
       end do
    endif

    ! close file
    if (.not.present(lu0)) call fclose(lu)

  end subroutine write_dftbp_gen

  !> Write the crystal structure in pyscf format (python script)
  module subroutine write_pyscf(c,file,ti)
    use tools_io, only: fopen_write, fclose, string, nameguess
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti

    integer :: lu, i, j

    lu = fopen_write(file,ti=ti)
    if (c%ismolecule) then
       write (lu,'("from pyscf import gto")')
       write (lu,'("")')
       write (lu,'("mol = gto.Mole()")')
       write (lu,'("mol.atom = ''''''")')
       do i = 1, c%ncel
          write (lu,'(A,3(" ",A))') string(nameguess(c%spc(c%atcel(i)%is)%z,.true.)),&
             (string(c%atcel(i)%r(j)+c%molx0(j),'f',18,10),j=1,3)
       end do
       write (lu,'("''''''")')
       write (lu,'("mol.unit = ''Bohr''")')
       write (lu,'("mol.basis = ''aug-cc-pvtz''")')
       write (lu,'("mol.verbose = 4")')
       write (lu,'("mol.spin = 0")')
       write (lu,'("mol.charge = 0")')
       write (lu,'("mol.build()")')
    else
       write (lu,'("from pyscf.pbc import gto")')
       write (lu,'("")')
       write (lu,'("cell = gto.Cell()")')
       write (lu,'("cell.atom = ''''''")')
       do i = 1, c%ncel
          write (lu,'(A,3(" ",A))') string(nameguess(c%spc(c%atcel(i)%is)%z,.true.)),&
             (string(c%atcel(i)%r(j),'f',18,10),j=1,3)
       end do
       write (lu,'("''''''")')
       write (lu,'("cell.a = ''''''")')
       do i = 1, 3
          write (lu,'("  ",1p,3(E22.14," "))') c%m_x2c(:,i)
       end do
       write (lu,'("''''''")')

       write (lu,'("cell.unit = ''Bohr''")')
       write (lu,'("cell.basis = ''gth-szv''")')
       write (lu,'("cell.pseudo = ''gth-pade''")')
       write (lu,'("cell.verbose = 4")')
       write (lu,'("cell.build()")')
    end if
    call fclose(lu)

  end subroutine write_pyscf

  !> Write the crystal or molecualr structure in FHIaims geometry.in
  !> format. If frac = .true., use atom_frac instead of atom if c is
  !> a crystal.
  module subroutine write_fhi(c,file,frac,rklength,ti,errmsg)
    use tools_io, only: fopen_write, fclose, string, nameguess
    use param, only: bohrtoa
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    logical, intent(in) :: frac
    real*8, intent(in), optional :: rklength
    type(thread_info), intent(in), optional :: ti
    character(len=:), allocatable, intent(inout), optional :: errmsg

    integer :: lu, i, j, nk(3)
    character*2 :: name

    nk = 0
    if (present(rklength)) &
       call c%get_kpoints(rklength,nk)

    lu = fopen_write(file,ti=ti)
    write (lu,'("## FHIaims input file generated by critic2.")')
    if (.not.c%ismolecule) then
       do i = 1, 3
          write (lu,'("lattice_vector ",3(A," "))') (string(c%m_x2c(j,i) * bohrtoa,'f',18,10),j=1,3)
       end do
    end if
    do i = 1, c%ncel
       name = nameguess(c%spc(c%atcel(i)%is)%z,.true.)
       if (frac .and. .not.c%ismolecule) then
          write (lu,'("atom_frac ",4(" ",A))') (string(c%atcel(i)%x(j),'f',18,10),j=1,3),&
             name
       else
          write (lu,'("atom ",4(" ",A))') (string((c%atcel(i)%r(j)+c%molx0(j))*bohrtoa,'f',18,10),j=1,3),&
             name
       end if
    end do
    call fclose(lu)

    ! control.in template; a molecule has no k-point grid or cell relaxation
    if (present(rklength) .and. (c%ismolecule .or. all(nk > 0))) then
       lu = fopen_write(trim(file) // "_control",errstop=.not.present(errmsg),ti=ti)
       if (lu < 0) then
          errmsg = "Could not open file for writing: " // trim(file) // "_control"
          return
       end if
       write (lu,'("xc b86bpbe")')
       write (lu,'("spin none")')
       write (lu,'("charge 0")')
       write (lu,'("output_level MD_light")')
       write (lu,'("xdm lightdenser")')
       write (lu,'("relativistic atomic_zora scalar")')
       write (lu,'("")')
       write (lu,'("sc_accuracy_rho 1e-7")')
       write (lu,'("")')
       write (lu,'("relax_geometry bfgs 0.005")')
       if (.not.c%ismolecule) &
          write (lu,'("relax_unit_cell full")')
       write (lu,'("max_relaxation_steps 200")')
       if (.not.c%ismolecule) then
          write (lu,'("")')
          write (lu,'("k_grid",3(" ",A))') (string(nk(i)),i=1,3)
       end if
       call fclose(lu)
    end if

  end subroutine write_fhi

  !> Write a TINKER frac file with tiny FF parametrization.
  module subroutine write_tinkerfrac(c,file,ti,errmsg)
    use tools_io, only: fopen_write, string, fclose, nameguess, ioj_right, ioj_left, ferror, faterr,&
       warning
    use tools, only: tiny_atom_type
    use types, only: realloc
    use param, only: bohrtoa
    use fragmentmod, only: fragment
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti
    character(len=:), allocatable, intent(inout), optional :: errmsg

    integer :: i, j, nn, lu
    integer :: iz, nneig, ityp
    type(fragment) :: fr
    integer, allocatable :: imap(:), ineig(:)
    logical :: dowarn

    ! merge all molecules into the onemotif
    call fr%merge_array(c%mol(1:c%nmol),.false.)

    ! build the atom map
    allocate(imap(c%ncel))
    imap = 0
    nn = 0
    do i = 1, fr%nat
       imap(fr%at(i)%cidx) = i
    end do
    if (any(imap == 0)) then
       if (present(errmsg)) then
          errmsg = "Cannot write a TINKER frac file: some atoms are not in any molecule&
             & (not a molecular crystal?)"
          return
       end if
       call ferror ('write_tinkerfrac',&
          'some atoms are not mapped into molecular fragments; perhaps not a molecular crystal?',faterr)
    end if

    ! open file
    lu = fopen_write(file,ti=ti)

    ! line 1: number of atoms and title (the spaces at the end are there for the USPEX reader)
    write (lu,'(A,"          ")') string(c%ncel)

    ! line 2: cell parameters (the spaces at the end are there for the USPEX reader)
    write (lu,'(6(A," "),"          ")') (string(c%aa(i)*bohrtoa,'f',decimal=8),i=1,3), &
       (string(c%bb(i),'f',decimal=8),i=1,3)

    ! do the atom typing and write the atom list
    dowarn = .false.
    allocate(ineig(10))
    do i = 1, fr%nat
       ! type of atom
       iz = fr%spc(fr%at(i)%is)%z
       nneig = c%nstar(fr%at(i)%cidx)%ncon
       ityp = tiny_atom_type(iz,nneig)
       dowarn = dowarn .or. (ityp == 0)

       ! neighbor list
       if (nneig > size(ineig,1)) call realloc(ineig,nneig)
       do j = 1, nneig
          ineig(j) = imap(c%nstar(fr%at(i)%cidx)%idcon(j))
       end do

       write (lu,'(999(A," "))') string(i,5,ioj_right), &
          string(nameguess(iz,.true.),5,ioj_left), &
          (string(fr%at(i)%x(j),'f',12,8,ioj_right),j=1,3), string(ityp),&
          (string(ineig(j)),j=1,nneig)
    end do
    deallocate(imap,ineig)

    ! close and clean up
    if (dowarn) &
       call ferror('write_tinkerfrac','some atom types could not be assigned',warning)
    call fclose(lu)

  end subroutine write_tinkerfrac

  !> Write a PDB file. The optional arguments cp, cpcel, ixzassign are
  !> for the PDB writer including critical points and bond paths.
  module subroutine write_pdb(c,corig,file,cp,cpcel,ixzassign,pdbstrong,ti)
    use tools_io, only: fopen_write, string, fclose, upper, ioj_right, ioj_left, nameguess
    use tools_math, only: gcd
    use param, only: bohrtoa
    class(crystal), intent(in) :: c
    class(crystal), intent(in) :: corig
    character*(*), intent(in) :: file
    type(cp_type), intent(in), optional :: cp(:)
    type(cp_type), intent(in), optional :: cpcel(:)
    integer, intent(in), optional :: ixzassign(:)
    real*8, intent(in), optional :: pdbstrong
    type(thread_info), intent(in), optional :: ti

    integer :: lu
    integer, allocatable :: nis(:)
    integer :: i, icount, iz, idx, i1, i2, iz1, iz2
    real*8 :: maxdv, x(3), pdbstrong_
    character(len=:), allocatable :: str
    character*1 :: sw, let
    character*2 :: atsym, aux1, aux2
    character*4 :: name, segid
    character*11 :: spg
    integer, allocatable :: icountneq(:), assignneq(:)

    character(*), parameter :: letters = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'

    ! process options
    pdbstrong_ = 0.1d0
    if (present(pdbstrong)) pdbstrong_ = pdbstrong

    ! open file
    lu = fopen_write(file,ti=ti)
    write (lu,'("HEADER    UNKNOWN FUNCTION                        01-JAN-01   9Z9Z              ")')
    write (lu,'("TITLE     PDB FILE GENERATED BY CRITIC2, IGNORE ALL ENTRIES EXCEPT              ")')
    write (lu,'("TITLE    2 HETATM, CRYST1, SCALEn                                               ")')
    write (lu,'("COMPND    MOL_ID: 1                                                             ")')
    write (lu,'("SOURCE    MOL_ID: 1                                                             ")')
    write (lu,'("KEYWDS    UNKNOWN                                                               ")')
    write (lu,'("EXPDTA    X-RAY DIFFRACTION                                                     ")')
    write (lu,'("AUTHOR    CRITIC2                                                               ")')
    write (lu,'("REVDAT   1   01-JAN-01 9Z9Z    0                                                ")')
    write (lu,'("REMARK   2                                                                      ")')
    write (lu,'("REMARK   2 RESOLUTION.    2.35 ANGSTROMS.                                       ")')
    write (lu,'("REMARK   3 REFINEMENT.                                                          ")')
    write (lu,'("HET    UNL  A   11  ",A,"     UNKNOWN                                           ")') &
       string(c%ncel,5)

    ! file name
    str = trim(adjustl(upper(c%origin_label())))
    icount=0
    do i = 1, len(str), 55
       icount = icount + 1
       write (lu,'("HETNAM  ",A2," UNL ",A55,"          ")') string(icount), str(i:min(i+54,len(str)))
    end do

    ! empirical formula
    if (.not.corig%haveocc) then
       allocate(nis(c%nspc))
       nis = 0
       do i = 1, corig%nneq
          nis(corig%at(i)%is) = nis(corig%at(i)%is) + 1
       end do
       maxdv = gcd(nis,c%nspc)
       str = ""
       do i = 1, c%nspc
          str = str // string(c%spc(i)%name) // "(" // string(nint(nis(i)/maxdv)) // ") "
       end do
    else
       ! occupancy-weighted empirical formula
       str = corig%formula_string(.true.)
    end if
    str = trim(adjustl(str))
    icount=0
    do i = 1, len(str), 51
       icount = icount + 1
       write (lu,'("FORMUL   1  UNL ",A2," ",A51,"          ")') string(icount), str(i:min(i+50,len(str)))
    end do

    ! lattice parameters
    if (.not.c%ismolecule) then
       if (c%havesym > 0) then
          spg = c%spg%international_symbol
       else
          spg = "P1"
       end if
       write (lu,'("CRYST1",3(F9.3),3(F7.2)," ",2(A),"          ")') c%aa * bohrtoa, c%bb,&
          string(spg,11), string(c%nmol,4)
       write (lu,'("SCALE1    ",3(F10.6),"     ",F10.5,"                         ")') c%m_c2x(1,:) / bohrtoa, 0d0
       write (lu,'("SCALE2    ",3(F10.6),"     ",F10.5,"                         ")') c%m_c2x(2,:) / bohrtoa, 0d0
       write (lu,'("SCALE3    ",3(F10.6),"     ",F10.5,"                         ")') c%m_c2x(3,:) / bohrtoa, 0d0
    end if

    ! count equivalent CPs
    allocate(icountneq(c%nneq),assignneq(c%ncel))
    icountneq = -1
    assignneq = -1

    ! atom entries
    do i = 1, c%ncel
       if (c%ismolecule) then
          x = (c%atcel(i)%r + c%molx0) * bohrtoa
       else
          x = c%atcel(i)%r * bohrtoa
       end if
       iz = c%spc(c%atcel(i)%is)%z
       atsym = adjustl(nameguess(iz,.true.))

       if (iz < 123) then
          if (present(cpcel)) then
             idx = cpcel(i)%idx
          else
             idx = corig%atcel(i)%idx
          end if
          icountneq(idx) = icountneq(idx) + 1
          assignneq(i) = icountneq(idx)
          i1 = modulo(icountneq(idx),len(letters)) + 1
          let = letters(i1:i1)
       else
          i1 = modulo(assignneq(ixzassign(i)),len(letters)) + 1
          let = letters(i1:i1)
       end if

       if (iz <= 118) then
          i1 = modulo(corig%idatcelmol(1,i) - 1,len(letters)) + 1
          segid = string(letters(i1:i1),4,ioj_left)

          ! atom
          write (lu,'("HETATM",A," ",A," UNL A",A,A,"   ",3(F8.3),2(F6.2),"      ",A4,A2,"  ")') &
             string(i,5,ioj_right), string(c%spc(c%atcel(i)%is)%name,4,ioj_left),&
             string(idx,4,ioj_right), let, x, 1d0, 1d0, segid, atsym
       elseif (iz == 119) then
          ! ncp
          write (lu,'("HETATM",A," ",A," UNL N",A,A,"   ",3(F8.3),2(F6.2),"          ",A2,"  ")') &
             string(i,5,ioj_right), string(c%spc(c%atcel(i)%is)%name,4,ioj_left),&
             string(idx,4,ioj_right), let, x, 1d0, 1d0, atsym
       elseif (iz == 120) then
          ! bcp
          !! entry in the name field
          i1 = cp(idx)%ipath(1)
          i2 = cp(idx)%ipath(2)
          if (i1 <= 0 .or. i1 > corig%nneq) then
             iz1 = -1
             aux1 = "??"
          else
             iz1 = corig%spc(corig%at(i1)%is)%z
             aux1 = string(nameguess(iz1,.true.),2)
          end if
          if (i2 <= 0 .or. i2 > corig%nneq) then
             iz2 = -1
             aux2 = "??"
          else
             iz2 = corig%spc(corig%at(i2)%is)%z
             aux2 = string(nameguess(corig%spc(corig%at(i2)%is)%z,.true.),2)
          end if
          if (iz1 > iz2) then
             name = adjustr(aux1) // adjustl(aux2)
          else
             name = adjustr(aux2) // adjustl(aux1)
          end if

          !! entry in the segid field
          segid = get_segid_field(i1,i2)

          !! entry in the strong/weak field
          if (cp(idx)%s%f > pdbstrong_) then
             sw = "S"
          else
             sw = "W"
          end if
          write (lu,'("HETATM",A," ",A,A,"UNL B",A,A,"   ",3(F8.3),2(F6.2),"      ",A4,A2,"  ")') &
             string(i,5,ioj_right), adjustl(name), sw, string(idx,4,ioj_right), let, x, 1d0, 1d0, segid, atsym
       elseif (iz == 121) then
          ! rcp
          write (lu,'("HETATM",A," ",A," UNL R",A,A,"   ",3(F8.3),2(F6.2),"          ",A2,"  ")') &
             string(i,5,ioj_right), string(c%spc(c%atcel(i)%is)%name,4,ioj_left),&
             string(idx,4,ioj_right), let, x, 1d0, 1d0, atsym
       elseif (iz == 122) then
          ! ccp
          write (lu,'("HETATM",A," ",A," UNL C",A,A,"   ",3(F8.3),2(F6.2),"          ",A2,"  ")') &
             string(i,5,ioj_right), string(c%spc(c%atcel(i)%is)%name,4,ioj_left),&
             string(idx,4,ioj_right), let, x, 1d0, 1d0, atsym
       elseif (iz == 123) then
          !! entry in the segid field
          segid = get_segid_field(cp(cpcel(ixzassign(i))%idx)%ipath(1),cp(cpcel(ixzassign(i))%idx)%ipath(2))

          ! xz (bond path)
          write (lu,'("HETATM",A," ",A," UNL Z",A,A,"   ",3(F8.3),2(F6.2),"      ",A4,A2,"  ")') &
             string(i,5,ioj_right), string(c%at(i)%name,4,ioj_left), string(cpcel(ixzassign(i))%idx,4,ioj_right),&
             let, x, 1d0, 1d0, segid, string(c%spc(c%atcel(i)%is)%name,2,ioj_left)
       end if
    end do
    call fclose(lu)

  contains
    function get_segid_field(i1in,i2in) result(segid)
      integer, intent(in) :: i1in, i2in
      character*4 :: segid

      integer :: i1, i2, im1, im2, ix1, ix2

      if (i1in <= 0 .or. i2in <= 0 .or. i1in > corig%nneq .or. i2in > corig%nneq) then
         segid = "????"
         return
      end if

      i1 = corig%idatcelmol(1,i1in)
      i2 = corig%idatcelmol(1,i2in)
      im1 = modulo(i1 - 1,len(letters)) + 1
      im2 = modulo(i2 - 1,len(letters)) + 1
      ix1 = modulo((i1-1) / len(letters),10)
      ix2 = modulo((i2-1) / len(letters),10)
      if (im1 > im2 .or. (im1 == im2 .and. ix1 > ix2)) then
         segid = letters(im2:im2) // string(ix2) // letters(im1:im1) // string(ix1)
      else
         segid = letters(im1:im1) // string(ix1) // letters(im2:im2) // string(ix2)
      end if

    end function get_segid_field

  end subroutine write_pdb

  !> Write a CASTEP cell input template
  module subroutine write_castep_cell(c,file,rklength,ti)
    use tools_io, only: fopen_write, fclose, string, nameguess, upper
    use param, only: bohrtoa
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    real*8, intent(in), optional :: rklength
    type(thread_info), intent(in), optional :: ti

    integer :: i, j, lu, nk(3), iz
    real*8 :: rk
    character*2 :: sym

    rk = 40d0
    if (present(rklength)) rk = rklength

    lu = fopen_write(file,ti=ti)
    write (lu,'("## CASTEP input file generated by critic2.")')
    write (lu,*)
    write (lu,'("%block lattice_abc")')
    write (lu,'("ang")')
    write (lu,'("  ",3(" ",A))') (string(c%aa(i) * bohrtoa,'f',decimal=10),i=1,3)
    write (lu,'("  ",3(" ",A))') (string(c%bb(i),'f',decimal=5),i=1,3)
    write (lu,'("%endblock lattice_abc")')
    write (lu,*)

    write (lu,'("%block positions_frac")')
    do i = 1, c%ncel
       iz = c%spc(c%atcel(i)%is)%z
       sym = nameguess(iz,.true.)
       sym(1:1) = upper(sym(1:1))
       write (lu,'("  ",4(" ",A))') sym, (string(c%atcel(i)%x(j),'f',decimal=10),j=1,3)
    end do
    write (lu,'("%endblock positions_frac")')
    write (lu,*)

    call c%get_kpoints(rk,nk)
    write (lu,'("kpoint_mp_grid ",3(A," ")/)') (string(nk(i)),i=1,3)

    call fclose(lu)

  end subroutine write_castep_cell

  !> Write an ALAMODE file.
  module subroutine write_alamode(c,file,ti)
    use tools_io, only: fopen_write, fopen_append, string, fclose, nameguess
    class(crystal), intent(in) :: c
    character*(*), intent(in) :: file
    type(thread_info), intent(in), optional :: ti

    character(len=:), allocatable :: aux
    integer :: i, j, lu

    lu = fopen_write(file,ti=ti)
    write (lu,'("&general")')
    write (lu,'("  PREFIX = crystal")')
    write (lu,'("  MODE = suggest")')
    write (lu,'("  NAT = ",A)') string(c%ncel)
    write (lu,'("  NKD = ",A)') string(c%nspc)

    ! species string
    aux = ""
    do i = 1, c%nspc
       if (i > 1) aux = aux // " "
       aux = aux // trim(c%spc(i)%name)
    end do
    write (lu,'("  KD = ",A)') aux

    write (lu,'("/")')
    write (lu,'("&interaction")')
    write (lu,'("  NORDER = 1  # 1: harmonic, 2: cubic, ..")')
    write (lu,'("/")')
    write (lu,'("&cell")')
    write (lu,'("1.0")')
    do i = 1, 3
       write (lu,'(3(A," "))') (string(c%m_x2c(j,i),'f',20,12),j=1,3)
    end do
    write (lu,'("/")')
    write (lu,'("&cutoff")')
    write (lu,'("  *-* None")')
    write (lu,'("/")')
    write (lu,'("&position")')
    do i = 1, c%ncel
       write (lu,'(4(A," "))') string(c%atcel(i)%is), (string(c%atcel(i)%x(j),'f',20,12),j=1,3)
    end do
    write (lu,'("/")')

    call fclose(lu)

  end subroutine write_alamode

  !> Write a grid to a cube file. The input is the crystal (c),
  !> the grid in 3D array form (g), the filename (file), and whether
  !> to write the whole cube or only the header (onlyheader). If xd0
  !> is given, use it as the metric of the cube; otherwise, use the
  !> unit cell. If x00 is given, use it as the origin of the cube
  !> (in bohr). Otherwise, use the crystal's molx0.
  module subroutine writegrid_cube(c,g,file,onlyheader,binary,xd0,x00,ishift0,ti)
    use global, only: precisecube
    use tools_io, only: fopen_write, fclose
    use param, only: eye
    class(crystal), intent(in) :: c
    real*8, intent(in), allocatable :: g(:,:,:)
    character*(*), intent(in) :: file
    logical, intent(in) :: onlyheader
    logical, intent(in) :: binary
    real*8, intent(in), optional :: xd0(3,3)
    real*8, intent(in), optional :: x00(3)
    integer, intent(in), optional :: ishift0(3)
    type(thread_info), intent(in), optional :: ti

    integer :: n(3), i, ix, iy, lu, ishift(3)
    integer :: iix, iiy, iiz
    real*8 :: xd(3,3), x0(3), rshift(3)

    ! grid size
    if (onlyheader.and..not.allocated(g)) then
       n = 1
    else
       do i = 1, 3
          n(i) = size(g,i)
       end do
    end if

    ! process optional arguments
    ishift = 0
    if (present(ishift0)) then
       ishift = ishift0
    end if
    rshift = real(ishift,8) / n
    rshift = c%x2c(rshift)
    if (present(xd0)) then
       xd = xd0
    else
       xd = eye
       do i = 1, 3
          xd(:,i) = c%x2c(xd(:,i))
          xd(:,i) = xd(:,i) / real(n(i),8)
       end do
    endif
    if (present(x00)) then
       x0 = x00
    else
       x0 = c%molx0
    endif

    ! write
    if (binary) then
       lu = fopen_write(file,form="unformatted",ti=ti)
       write(lu) c%ncel, x0
       write(lu) n, xd
       do i = 1, c%ncel
          write(lu) c%spc(c%atcel(i)%is)%z, 0d0, c%atcel(i)%r(:) + c%molx0 - rshift
       end do
       write (lu) g
    else
       lu = fopen_write(file,ti=ti)
       write(lu,'("critic2-cube")')
       write(lu,'("critic2-cube")')
       if (precisecube) then
          write(lu,'(I5," ",3(E22.14E3," "))') c%ncel, x0
          do i = 1, 3
             write(lu,'(I5," ",3(E22.14E3," "))') n(i), xd(:,i)
          end do
          do i = 1, c%ncel
             write(lu,'(I5," ",F5.1," ",3(E22.14E3," "))') c%spc(c%atcel(i)%is)%z, 0d0, &
                c%atcel(i)%r(:) + c%molx0 - rshift
          end do
       else
          write(lu,'(I5,3(F12.6))') c%ncel, x0
          do i = 1, 3
             write(lu,'(I5,3(F12.6))') n(i), xd(:,i)
          end do
          do i = 1, c%ncel
             write(lu,'(I4,F5.1,F11.6,F11.6,F11.6)') c%spc(c%atcel(i)%is)%z, 0d0, &
                c%atcel(i)%r(:) + c%molx0 - rshift
          end do
       end if
       if (.not.onlyheader) then
          do iix = 0, n(1)-1
             ix = modulo(iix + ishift(1),n(1)) + 1
             do iiy = 0, n(2)-1
                iy = modulo(iiy + ishift(2),n(2)) + 1
                if (precisecube) then
                   write (lu,'(6(" ",E22.14E3))') (g(ix,iy,modulo(iiz+ishift(3),n(3))+1),iiz=0,n(3)-1)
                else
                   write (lu,'(1p,6(" ",E12.5E3))') (g(ix,iy,modulo(iiz+ishift(3),n(3))+1),iiz=0,n(3)-1)
                end if
             enddo
          enddo
       end if
    end if
    call fclose(lu)

  end subroutine writegrid_cube

  !> Write a grid to a VASP CHGCAR file. The input is the crystal (c),
  !> the grid in 3D array form (g), the filename (file), and whether
  !> to write the whole cube or only the header (onlyheader).
  module subroutine writegrid_vasp(c,g,file,onlyheader,nov,ishift0,ti)
    use tools_io, only: fopen_write, string, nameguess, fclose
    use param, only: bohrtoa
    class(crystal), intent(in) :: c
    real*8, intent(in), allocatable :: g(:,:,:)
    character*(*), intent(in) :: file
    logical, intent(in) :: onlyheader
    logical, intent(in) :: nov
    integer, intent(in), optional :: ishift0(3)
    type(thread_info), intent(in), optional :: ti

    integer :: n(3), i, j, ix, iy, iz, lu, ishift(3), nat
    character(len=:), allocatable :: line0, aux
    real*8 :: xshift(3)

    ! grid size
    if (onlyheader.and..not.allocated(g)) then
       n = 1
    else
       do i = 1, 3
          n(i) = size(g,i)
       end do
    end if

    ! process optional arguments
    ishift = 0
    if (present(ishift0)) then
       ishift = ishift0
    end if
    xshift = real(ishift,8) / n

    lu = fopen_write(file,ti=ti)
    write (lu,'("CHGCAR generated by critic2")')
    write (lu,'("1.0")')
    do i = 1, 3
       write (lu,'(1p,3(E22.14," "))') c%m_x2c(:,i) * bohrtoa
    end do

    ! species line
    line0 = ""
    do i = 1, c%nspc
       aux = line0 // " " // string(nameguess(c%spc(i)%z,.true.))
       line0 = aux
    end do
    write (lu,'(A)') line0

    ! number of atoms line
    line0 = ""
    do i = 1, c%nspc
       nat = 0
       do j = 1, c%ncel
          if (c%atcel(j)%is == i) nat = nat + 1
       end do
       aux = line0 // " " // string(nat)
       line0 = aux
    end do
    write (lu,'(A)') line0

    ! positions
    write (lu,'("Direct")')
    do i = 1, c%nspc
       do j = 1, c%ncel
          if (c%atcel(j)%is == i) &
             write (lu,'(1p,3(E22.14," "))') c%atcel(j)%x - xshift
       end do
    end do
    write (lu,*)
    write (lu,'(3(I5," "))') n
    if (.not.onlyheader) then
       if (nov) then
          write (lu,'(5(" ",e22.14))') &
             (((g(modulo(ix+ishift(1),n(1))+1,modulo(iy+ishift(2),n(2))+1,modulo(iz+ishift(3),n(3))+1),&
             ix=0,n(1)-1),iy=0,n(2)-1),iz=0,n(3)-1)
       else
          write (lu,'(5(" ",e22.14))') &
             (((g(modulo(ix+ishift(1),n(1))+1,modulo(iy+ishift(2),n(2))+1,modulo(iz+ishift(3),n(3))+1)*c%omega,&
             ix=0,n(1)-1),iy=0,n(2)-1),iz=0,n(3)-1)
       end if
    end if
    call fclose(lu)

  end subroutine writegrid_vasp

  !> Write a grid to a xsf file. The input is the crystal (c), the
  !> grid in 3D array form (g), the filename (file), and whether to
  !> write the whole xsf or only the structure (onlyheader).
  module subroutine writegrid_xsf(c,g,file,onlyheader,ishift0,ti)
    use tools_io, only: fopen_write, fclose, string, ferror, faterr
    use param, only: bohrtoa
    class(crystal), intent(in) :: c
    real*8, intent(in), allocatable :: g(:,:,:)
    character*(*), intent(in) :: file
    logical, intent(in) :: onlyheader
    integer, intent(in), optional :: ishift0(3)
    type(thread_info), intent(in), optional :: ti

    real*8 :: x(3), rshift(3)
    integer :: n(3), i, j, ix, iy, iz, lu, ishift(3)

    if (c%ismolecule) then
       call ferror('writegrid_xsf','molecular xsf files not supported yet',faterr)
    end if

    ! grid size
    if (onlyheader .and..not.allocated(g)) then
       n = 1
    else
       do i = 1, 3
          n(i) = size(g,i)
       end do
    end if

    ! process optional arguments
    ishift = 0
    if (present(ishift0)) then
       ishift = ishift0
    end if
    rshift = real(ishift,8) / n
    rshift = c%x2c(rshift)

    lu = fopen_write(file,ti=ti)
    write (lu,'("## xsf file generated by critic2")')
    write (lu,'("CRYSTAL")')
    write (lu,'("PRIMVEC")')
    do i = 1, 3
       write (lu,'(1p,3(E22.14," "))') c%m_x2c(:,i) * bohrtoa
    end do
    write (lu,'("CONVVEC")')
    do i = 1, 3
       write (lu,'(1p,3(E22.14," "))') c%m_x2c(:,i) * bohrtoa
    end do

    write (lu,'("PRIMCOORD")')
    write (lu,'(A," 1")') string(c%ncel)
    do j = 1, c%ncel
       write (lu,'(A," ",1p,3(E22.14," "))') string(c%spc(c%atcel(j)%is)%z), &
          (c%atcel(j)%r - rshift) * bohrtoa
    end do
    if (.not.onlyheader) then
       write (lu,'("BEGIN_BLOCK_DATAGRID3D")')
       write (lu,'("critic2:grid")')
       write (lu,'("DATAGRID_3D_GRID")')
       write (lu,'(3(A," "))') (string(n(j)+1),j=1,3)
       x = 0d0
       write (lu,'(1p,3(" ",e22.14))') x
       do i = 1, 3
          x = 0d0
          x(i) = 1d0
          x = c%x2c(x) * bohrtoa
          write (lu,'(1p,3(" ",e22.14))') x
       end do
       write (lu,'(1p,5(" ",e22.14))') (((g(modulo(ix+ishift(1),n(1))+1,modulo(iy+ishift(2),n(2))+1,&
          modulo(iz+ishift(3),n(3))+1),ix=0,n(1)),iy=0,n(2)),iz=0,n(3))
       write (lu,'("END_DATAGRID_3D")')
       write (lu,'("END_BLOCK_DATAGRID3D")')
    end if

    call fclose(lu)

  end subroutine writegrid_xsf

  !> Detect the write format from the file and return it in isformat.
  module subroutine struct_detect_write_format(file,isformat)
    use param, only: &
       isformat_w_unknown, isformat_w_xyz, isformat_w_gjf, isformat_w_cml, isformat_w_obj,&
       isformat_w_ply, isformat_w_off, isformat_w_gaussian_periodic, isformat_w_qein,&
       isformat_w_aimsin, isformat_w_vasp, isformat_w_abinit, isformat_w_elk,&
       isformat_w_tessel,&
       isformat_w_critic, isformat_w_cif, isformat_w_crystal, isformat_w_shelx,&
       isformat_w_octave, isformat_w_dcpdb, isformat_w_gulp, isformat_w_lammps,&
       isformat_w_siesta_fdf, isformat_w_siesta_struct, isformat_w_dftbp_hsd,&
       isformat_w_dftbp_gen, isformat_w_pyscf, isformat_w_tinkerfrac, isformat_w_pdb,&
       isformat_w_castepcell, isformat_w_alamode
    use tools_io, only: equal, lower, splitext
    use param, only: dirsep
    character*(*), intent(in) :: file
    integer, intent(out) :: isformat

    character(len=:), allocatable :: wext, wext2, wroot
    integer :: idx

    ! the extension; for a file without one (POSCAR), the base name itself
    call splitext(file,wroot,wext)
    if (len(wext) > 0) then
       wext = lower(wext)
    else
       wext = lower(wroot(index(wroot,dirsep,back=.true.)+1:))
       wroot = ""
    end if
    if (equal(wext,'xyz')) then
       isformat = isformat_w_xyz
    elseif (equal(wext,'gjf')) then
       isformat = isformat_w_gjf
    elseif (equal(wext,'cml')) then
       isformat = isformat_w_cml
    elseif (equal(wext,'obj')) then
       isformat = isformat_w_obj
    elseif (equal(wext,'ply')) then
       isformat = isformat_w_ply
    elseif (equal(wext,'off')) then
       isformat = isformat_w_off
    elseif (equal(wext,'gau')) then
       isformat = isformat_w_gaussian_periodic
    elseif (equal(wext,'in')) then
       idx = index(wroot,'.',.true.)
       if (idx > 0) then
          wext2 = lower(wroot(idx+1:))
          if (equal(wext2,'scf')) then
             isformat = isformat_w_qein
          elseif (equal(wext2,'alm')) then
             isformat = isformat_w_alamode
          else
             idx = 0
          end if
       end if
       if (idx == 0) &
          isformat = isformat_w_aimsin
    elseif (equal(wext,'cell')) then
       isformat = isformat_w_castepcell
    elseif (equal(wext,'fhi')) then
       isformat = isformat_w_aimsin
    elseif (equal(wext,'pwi')) then
       isformat = isformat_w_qein
    elseif (equal(wext,'poscar') .or. equal(wext,'contcar')) then
       isformat = isformat_w_vasp
    elseif (equal(wext,'abin')) then
       isformat = isformat_w_abinit
    elseif (equal(wext,'elk')) then
       isformat = isformat_w_elk
    elseif (equal(wext,'tess')) then
       isformat = isformat_w_tessel
    elseif (equal(wext,'incritic').or.equal(wext,'cri')) then
       isformat = isformat_w_critic
    elseif (equal(wext,'cif')) then
       isformat = isformat_w_cif
    elseif (equal(wext,'d12').or.equal(wext,'34')) then
       isformat = isformat_w_crystal
    elseif (equal(wext,'res')) then
       isformat = isformat_w_shelx
    elseif (equal(wext,'m')) then
       isformat = isformat_w_octave
    elseif (equal(wext,'db')) then
       isformat = isformat_w_dcpdb
    elseif (equal(wext,'gin')) then
       isformat = isformat_w_gulp
    elseif (equal(wext,'lammps')) then
       isformat = isformat_w_lammps
    elseif (equal(wext,'fdf')) then
       isformat = isformat_w_siesta_fdf
    elseif (equal(wext,'struct_in')) then
       isformat = isformat_w_siesta_struct
    elseif (equal(wext,'hsd')) then
       isformat = isformat_w_dftbp_hsd
    elseif (equal(wext,'gen')) then
       isformat = isformat_w_dftbp_gen
    elseif (equal(wext,'pyscf')) then
       isformat = isformat_w_pyscf
    elseif (equal(wext,'frac')) then
       isformat = isformat_w_tinkerfrac
    elseif (equal(wext,'pdb')) then
       isformat = isformat_w_pdb
    else
       isformat = isformat_w_unknown
    end if

  end subroutine struct_detect_write_format

end submodule write
