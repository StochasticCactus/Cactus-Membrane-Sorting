module tools


  implicit none

    type atom
        
        character(len=50) :: atom, resid, ident, code
        real ::  x, y, z
        integer :: n_atom, n_resid
        
     end type atom

contains

      subroutine sort_indices_by_values(values, indices)
        real, intent(in)  :: values(:)
        integer, intent(inout) :: indices(:)
        integer :: i, j, tmp
        do i = 1, size(indices) - 1
            do j = i + 1, size(indices)
                
                if (values(i) == 0) indices(i) = 0    

                if (values(indices(j)) < values(indices(i))) then
                    tmp = indices(i)
                    indices(i) = indices(j)
                    indices(j) = tmp
                end if
            end do
        end do
    end subroutine sort_indices_by_values

  subroutine sort_atoms(atoms, n_atoms, distances, sorted_atoms)
 
      integer :: i, j 
      integer, allocatable :: indices(:) 
      integer, intent(in) :: n_atoms 
      real, intent(in) :: distances  
      type(atom), intent(in) :: atoms
      type(atom), intent(out) :: sorted_atoms

      allocate(indices(n_atoms))
      allocate(sorted_atoms(n_atoms))
      allocate(clean_indeices(count(indices /= 0)))
      sorted_atoms(:).atoms = " "

      call sort_indices_by_values(distances, indices)
      
      clean_indices = pack(indices, mask = indices /= 0)

      do i = 1, maxval(clean_indices) - 1
        
        if (any(clean_indices == i)) then  
          do j = 1, n_atoms
              
              if (atoms(clean_indices(j).resid /= i)) exit
              if (sorted_atoms(j) /= " ") cycle
              if (sorted_atoms(j) == " ") sorted_atoms(j) = atoms(j)

          end do  
        end if
      end do


  end subroutine sort_atoms


  subroutine load_pdb_structure(filename, atoms, n_atoms, ierr)
      implicit none
      character(len=*), intent(in) :: filename
      type(atom), allocatable, intent(out) :: atoms(:)
      integer, intent(out) :: n_atoms, ierr

      character(len=256) :: line
      integer :: unit, ios, count, capacity
      type(atom), allocatable :: tmp(:)

      ierr = 0
      n_atoms = 0
      capacity = 0

      open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
      if (ios /= 0) then
        print *, "Error opening PDB file:", trim(filename)
        ierr = 1
        return
      end if

      allocate(tmp(0))
      count = 0

      do
        read(unit,'(A)',iostat=ios) line
        if (ios /= 0) exit

        if (line(1:6) == 'ATOM  ' .or. line(1:6) == 'HETATM') then
          count = count + 1
          if (count > capacity) then
            call grow_atom_array(tmp, 100)
            capacity = size(tmp)
          end if

          read(line(7:11),*,iostat=ios) tmp(count)%n_atom
          tmp(count)%atom  = adjustl(line(13:16))
          tmp(count)%resid = adjustl(line(18:20))
          read(line(23:26),*,iostat=ios) tmp(count)%n_resid
          tmp(count)%ident = adjustl(line(17:17))
          tmp(count)%code  = adjustl(line(27:27))
          read(line(31:38),*,iostat=ios) tmp(count)%x
          read(line(39:46),*,iostat=ios) tmp(count)%y
          read(line(47:54),*,iostat=ios) tmp(count)%z
        end if
      end do
    close(unit)

    n_atoms = count
    allocate(atoms(n_atoms))
    atoms = tmp(1:n_atoms)
    deallocate(tmp)
  end subroutine load_pdb_structure


    subroutine grow_atom_array(array, increment)
      implicit none
      type(atom), allocatable, intent(inout) :: array(:)
      integer, intent(in) :: increment
      type(atom), allocatable :: tmp(:)
      integer :: oldsize, newsize

      if (.not. allocated(array)) then
        allocate(array(increment))
        return
      end if

      oldsize = size(array)
      newsize = oldsize + increment
      allocate(tmp(newsize))
      tmp(1:oldsize) = array
      tmp(oldsize+1:newsize)%atom  = ''
      tmp(oldsize+1:newsize)%resid = ''
      tmp(oldsize+1:newsize)%ident = ''
      tmp(oldsize+1:newsize)%code  = ''
      tmp(oldsize+1:newsize)%x = 0.0
      tmp(oldsize+1:newsize)%y = 0.0
      tmp(oldsize+1:newsize)%z = 0.0
      tmp(oldsize+1:newsize)%n_atom = 0
      tmp(oldsize+1:newsize)%n_resid = 0
      call move_alloc(tmp, array)
    end subroutine grow_atom_array


              
    function PBCdistance(a, b, box) result(dist)
            real :: a(:), b(:), box(:)
            real :: dx, dy, dz, dist
            
            dx = abs(a(1) - b(1))
            dx = min(dx, abs(box(1) - dx))

            dy = abs(a(2) - b(2))
            dy = min(dy, abs(box(2) - dy))

            dz = abs(a(3) - b(3))
            dz = min(dz, abs(box(3) - dz))

            dist = sqrt(dx ** 2 + dy ** 2 + dz ** 2)
    end function PBCdistance    
    
    subroutine sort_heads(atoms, box, n_atoms, sel_atom, uplw)
        
        character(len=*), intent(in) :: sel_atom
        integer, intent(in) :: n_atoms
        integer, intent(in) :: atom_ids(:)
        real, intent(in) :: box(:)
        logical, allocatable, intent(out) uplw(:)
        integer :: i
        allocate(uplw(n_atoms))

        uplw = .false.
      
        do i = 1 n_atoms
            if (atom(i).atom == sel_atom)
            if (atoms(i).z >= real(box(2) / 2.0)) uplw(i) = .true.

        end do

    end subroutine sort_heads
    
    subroutine sort_lipids_by_leaflet(atoms, natoms, uplw, upper_leaflet, lower_leaflet)

      type(atom), intent(inout) :: atoms(:). upper_leaflet, lower_leaflte
      integer, intent(in) :: natoms
      logical, intent(in) :: uplw
      integer :: i, j
      
      by_leaflet = .false.

      do i = 1, natoms
          
        if (uplw(i)) then
            
          do j = 1, natoms
            
            if (atoms(i)%resid == atoms(j)%resid) then
               
               upper_leaflet(j).x = atoms(j).x
               upper_leaflet(j).y = atoms(j).y
               upper_leaflet(j).x = atoms(j).z

              end if
          end do

        else if (.not.uplw(i)) then
            
          do j = 1, natoms
            
            if (atoms(i)%resid == atoms(j)%resid) then

               lower_leaflet(j).x = atoms(j).x
               lower_leaflet(j).y = atoms(j).y
               lower_leaflet(j).x = atoms(j).z

              end if
          end do
        end if
      end do

    end subroutine sort_lipids_by_leaftlet
    
    subroutine write_pdb_frame(filename, atoms, unit)
        
      implicit none

        !==== Arguments ====
        character(len=*), intent(in) :: filename
        type(atom), intent(in)       :: atoms(:)
        integer, intent(in) :: unit
        !==== Local variables ====
        integer :: i
        integer :: ios
        character(len=100) :: line

        ! Open file for appending (status='unknown' allows creating if it doesn’t exist)
        open(newunit=unit, file=filename, status='unknown', position='append', action='write', iostat=ios)
        if (ios /= 0) then
            print *, "Error opening file:", trim(filename)
            return
        end if

        ! Write "MODEL" record (optional but standard for multi-frame PDBs)
        write(unit, '(A)') 'MODEL'

        ! Loop over atoms and write their info
        do i = 1, size(atoms)
            write(unit, '(A6, I5, 1X, A4, 1X, A3, 1X, I4, 4X, F8.3, F8.3, F8.3)') &
                'ATOM', atoms(i)%n_atom, trim(atoms(i)%atom), trim(atoms(i)%resid), &
                atoms(i)%n_resid, atoms(i)%x, atoms(i)%y, atoms(i)%z
        end do

        ! Write ENDMDL to separate frames
        write(unit, '(A)') 'ENDMDL'

        close(unit)
    end subroutine write_pdb_frame
     
    subroutine progressBar(progress)
        implicit none
        real, intent(in) :: progress
        integer :: PBWIDTH, lpad, rpad
        character(len=60) :: PBSTR, CTPBSTR

        PBWIDTH = 60
        PBSTR = "||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||"

        if (progress < 0.0) then
            lpad = 0
        else if (progress > 1.0) then
            lpad = PBWIDTH
        else
            lpad = int(progress * PBWIDTH)
        end if

        rpad = PBWIDTH - lpad

        if (lpad + rpad /= PBWIDTH) then
            lpad = PBWIDTH - rpad
        end if

        CTPBSTR = PBSTR(1:lpad)
        if (rpad > 0) CTPBSTR(lpad+1:lpad+rpad) = ' '

        write(*,'(a, a, f5.1, a2, a1, a1)', advance="no") char(13), ' progress: ', progress*100, '%'
        write(*,"(A)", advance="no") "["
        write(*,"(A)", advance="no") CTPBSTR
        write(*,"(A)", advance="no") "]"
        flush(6)
    end subroutine progressBar

    subroutine get_arguments(traj, index1, file_name, npoints)
        character(len=80), intent(out) :: traj, index1, sel, file_name
        character(len=80) :: arg
        integer, intent(out) :: npoints
        integer :: i, nargs
        integer :: ios = 0

        nargs = command_argument_count()

        if (nargs == 0) then
            call help()
            stop
        end if

        ! Check for help flag
        do i = 1, nargs
            call get_command_argument(i, arg)
            if (arg == "-h" .or. arg == "--help") then
                call help()
                stop
            end if
        end do

        ! Parse arguments
        i = 1
        do while (i <= nargs)
            call get_command_argument(i, arg)

            if (arg == "-f") then
                if (i+1 <= nargs) then
                    call get_command_argument(i+1, traj)
                    i = i + 2
                else
                    write(*, '(A)') 'Error: -f requires an argument'
                    stop
                end if
           else if (arg == "-sel") then
                if (i+1 <= nargs) then
                    call get_command_argument(i+1, sel)
                    i = i + 2
                else
                    write(*, '(A)') 'Error: -sel requires an argument'
                    stop
                end if
            else if (arg == "-npoints") then
            
                if (i+1 <= nargs) then
                call get_command_argument(i+1, arg)
                read(arg, *, iostat=ios) npoints
                if (ios /= 0) then
                    write(*, '(A)') 'Error: -npoints requires an integer value'
                    stop
                end if
                i = i + 2
            else
                write(*, '(A)') 'Error: -npoints requires an argument'
                stop
            else if (arg == "-o") then
                if (i+1 <= nargs) then
                    call get_command_argument(i+1, file_name)
                    i = i + 2
                else
                    write(*, '(A)') 'Error: -o requires an argument'
                    stop
                end if
            end if
        end do

    end subroutine get_arguments
  
program SORTING

    use gmxfort_trajectory
    use gmxfort_utils
    use tools

    implicit none
    
    !-----------------------------------------!
    ! Variable declarations
    !-----------------------------------------!
    
    ! Loop counters
    integer :: i, j, k, frame

    ! counts
    integer :: counts, n_atoms
    integer :: ncells
    
    integer :: sel_count, i_atom, pairs_count
    integer :: current_pos, last_pos
    integer :: file_size
    integer :: ios, ierr

    ! Logical flags
    logical :: next_frame

    ! Real variables
    real :: dists
    real :: coords(3)
    real :: box(3)
    real :: full_box(3,3)

    ! Character arrays
    character(len=80), allocatable :: sel_group(:)
    character(len=80), allocatable :: ref_group(:)
    character(len=80) :: line
    character(len=80) :: srl
    character(len=80), allocatable :: temp_ndx(:)

    !===========================================!
    ! Atom arrays (trajectory storage)
    !===========================================!
    type(atom), allocatable :: atoms(:)   ! main array storing all atoms in current frame
    type(atom), allocatable :: temp(:)    ! temporary array used for reallocation (grow-by-100)
    !=======================!
    type(Trajectory) :: trj
    !=======================!
    !-----------------------------------------!
    ! Read reference structure File           !
    !-----------------------------------------!
    traj_type = traj(len(trim(traj))-2:len(trim(traj))) 

    if (traj_type == "pdb") then
        open(1, file=traj, status="old", action="read")
        inquire(1, size=file_size)
    end if    
    
    if (traj_type == "xtc") then
        
        call trj%open(traj)

        

        call load_pdb_structure(structure_file, atoms, n_atoms, ierr)
        if (ierr /= 0) stop 'Failed to load PDB structure.'

    end if


    sel_count = i - 1
    i_atom = 0
    ierr = 0
    frame = 0
    next_frame = .false.
    current_pos = 0
    last_pos = 0

    !-----------------------------------------!
    ! Main frame reading loop
    !-----------------------------------------!
    do while (ierr >= 0)

        ios = 0
        next_frame = .false.
        i_atom = 0
        frame = frame + 1
        pairs_count = 0
        dists(:) = 0.0
  
        !-------------------------------------!
        ! PDB trajectory handling
        !-------------------------------------!
        if (traj_type == "pdb") then
        !-------------------------------------!
        ! PDB trajectory handling -> fill type(atom) array
        !-------------------------------------!
        if (traj_type == "pdb") then
          do while (.not. next_frame .and. ierr >= 0)
            read(1, '(A)', iostat=ierr) line
            if (ierr /= 0) exit

            if (line(1:6) == 'ATOM  ') then
              i_atom = i_atom + 1

              ! allocate on first use
              if (.not. allocated(atoms)) then
                allocate(atoms(100))
                ! zero numeric components for safety
                atoms(:)%x = 0.0
                atoms(:)%y = 0.0
                atoms(:)%z = 0.0
                atoms(:)%n_atom = 0
                atoms(:)%n_resid = 0
                atoms(:)%atom = ''
                atoms(:)%resid = ''
                atoms(:)%ident = ''
                atoms(:)%code = ''
              else if (i_atom > size(atoms)) then
                allocate(temp(size(atoms) + 100))
                ! init numeric components to avoid garbage
                temp(:)%x = 0.0
                temp(:)%y = 0.0
                temp(:)%z = 0.0
                temp(:)%n_atom = 0
                temp(:)%n_resid = 0
                temp(:)%atom = ''
                temp(:)%resid = ''
                temp(:)%ident = ''
                temp(:)%code = ''
                ! copy existing contents
                temp(1:size(atoms)) = atoms(1:size(atoms))
                if (allocated(atoms)) deallocate(atoms)
                call move_alloc(temp, atoms)
                if (allocated(temp)) deallocate(temp)
              end if

              ! Parse fields from fixed-column PDB line
              ! serial number (columns 7-11)
              read(line(7:11), *) atoms(i_atom)%n_atom

              ! atom name (cols 13-16); left-justified
              atoms(i_atom)%atom = adjustl(line(13:16))

              ! residue name (cols 18-20)
              atoms(i_atom)%resid = adjustl(line(18:20))

              ! residue sequence number (cols 23-26)
              read(line(23:26), *) atoms(i_atom)%n_resid

              ! optional identifier/code (cols 17 and 27 are often used for altLoc/chain - adjust if you want)
              atoms(i_atom)%ident = adjustl(line(17:17))
              atoms(i_atom)%code  = adjustl(line(27:27))

              ! coordinates: x (31:38), y (39:46), z (47:54)
              read(line(31:38), *) atoms(i_atom)%x
              read(line(39:46), *) atoms(i_atom)%y
              read(line(47:54), *) atoms(i_atom)%z

            else if (line(1:6) == 'ENDMDL' .or. line(1:3) == 'END') then
              next_frame = .true.

            else if (line(1:6) == 'CRYST1') then
              ! CRYST1 stores box lengths (columns 7:15, 16:24, 25:33)
              read(line(7:15), *) box(1)
              read(line(16:24), *) box(2)
              read(line(25:33), *) box(3)
            end if
          end do
        end if

        ! If EOF reached after reading some atoms, make sure frame still processed
        if (ierr < 0 .and. i_atom > 0) then
          next_frame = .true.
        end if
        !-------------------------------------!
        ! XTC trajectory handling
        !-------------------------------------!
        if (traj_type == "xtc") then
            frame = frame + trj%read_next(1)
            i_atom = trj%natoms()

            if (.not. allocated(atoms) .or. size(atoms) < i_atom) then
                write(*, *) "Error the Structure Was not Correctly loaded"
                STOP
            end if

            do k = 1, i_atom
                coords(:) = trj%x(1,k) * 10.0
                atoms(i).x = coords(1)
                atoms(i).y = coords(2)
                atoms(i).z = coords(3)
            end do

            full_box = trj%box(1)
            box(1) = sqrt(full_box(1,1)**2 + full_box(1,2)**2 + full_box(1,3)**2) * 10.0
            box(2) = sqrt(full_box(2,1)**2 + full_box(2,2)**2 + full_box(2,3)**2) * 10.0
            box(3) = sqrt(full_box(3,1)**2 + full_box(3,2)**2 + full_box(3,3)**2) * 10.0
        end if
        
        call geometric_center(atoms, atomtype, geometric_center)

        do i = 1 natoms
            
            if (any(ref_atoms.id == atoms(i).id)) cycle
            if (.not. any(lipid_types == atoms(i).resid)) cycle
            if (.not. atoms(i).atom == selection) cycle           

            coords2(1) = atoms(i).x
            coords2(2) = atoms(i).y
            coords2(3) = atoms(i).z

            dists(i) = PBCdistance(coords1, geometric_center, box)
          
        end do
      
        call sort_atoms(atoms, n_atoms, distances, sorted_atoms)
        call sort_heads(sorted_atoms, box, n_atoms, sel_atom, uplw)
        call sort_lipids_by_leaflet(sorted_atoms, natoms, uplw, is_upper_leaflet, is_lower_leaflet) 
          
    allocate(unique_resids(n))
    n_unique = 0

    ! Build unique residue list and remap atoms
    do i = 1, n
        found = .false.
        do j = 1, n_unique
            if (sorted_atoms(i)%resid == unique_resids(j)) then
                found = .true.
                exit
            end if
        end do

        if (.not. found) then
            n_unique = n_unique + 1
            unique_resids(n_unique) = sorted_atoms(i)%resid
        end if

        ! Assign new resid to the atom
        do j = 1, n_unique
            if (sorted_atoms(i)%resid == unique_resids(j)) then
                sorted_atoms(i)%resid = j
                exit
            end if
        end do
    end do


        do i = 1, n_atoms
          
          if (is_upper_leaflet(i)) upper_leaflet(i) = sorted_atoms(i)

          if (is_lower_leaflet(i)) lower_leaflet(i) = sorted_atoms(i)
        
        end do

  
        !Upper L10
        
        do i = 1, npartitions

           write(filename, '("Upper_L", I0, ".pdb")') partitions(i)
           
           mindex = count(upper_leaflet.resid <= partitions(i))

           call write_pdb_frame(filename, upper_leaflet(:mindex), i)

           write(filename, '("Lower_L", I0, ".pdb")') partitions(i) 
                    
           mindex = count(upper_leaflet.resid <= partitions(i))

           call write_pdb_frame(filename, lower_leaflet(:mindex), i)

        end do


        !-------------------------------------!
        ! Progress bar handling               !
        !-------------------------------------!
        if (traj_type == "pdb") inquire(1,pos=current_pos)
        if (traj_type == "xtc") then
            file_size = trj%NFRAMES
            current_pos = frame
        end if

        call progressBar(real(current_pos)/real(file_size))
        last_pos = current_pos

        if ((frame >= trj%NFRAMES) .and. (traj_type == 'xtc')) ierr = -1
        if (ierr < 0) exit
    end do

    !-----------------------------------------!
    ! Cleanup
    !-----------------------------------------!

    if (allocated(sel_group)) deallocate(sel_group)
    close(1)
end program SORTING
