module tools

  implicit none

  type atom
    character(len=50) :: atom, resid, ident, code
    real :: x, y, z
    integer :: n_atom, n_resid
  end type atom

contains

  subroutine sort_indices_by_values(values, indices, n)
    integer, intent(in) :: n
    real, intent(in) :: values(n)
    integer, intent(inout) :: indices(n)
    integer :: i, j, tmp
    real :: val_i, val_j
    
    do i = 1, n - 1
      do j = i + 1, n
        if (indices(i) == 0 .or. indices(j) == 0) cycle
        
        val_i = values(indices(i))
        val_j = values(indices(j))
        
        if (val_j < val_i) then
          tmp = indices(i)
          indices(i) = indices(j)
          indices(j) = tmp
        end if
      end do
    end do
  end subroutine sort_indices_by_values

  subroutine sort_lipids_by_distance(atoms, n_atoms, distances, sel_atom, sorted_atoms)
    integer, intent(in) :: n_atoms
    real, intent(in) :: distances(n_atoms)
    character(len=*), intent(in) :: sel_atom
    type(atom), intent(in) :: atoms(n_atoms)
    type(atom), intent(out) :: sorted_atoms(n_atoms)
    integer, allocatable :: resid_indices(:), unique_resids(:)
    real, allocatable :: resid_distances(:)
    integer :: i, j, n_lipids, lipid_idx, atom_idx
    logical :: found
    
    ! First, identify unique residues that have the selection atom
    n_lipids = 0
    allocate(unique_resids(n_atoms))
    allocate(resid_distances(n_atoms))
    
    do i = 1, n_atoms
      if (trim(adjustl(atoms(i)%atom)) /= trim(adjustl(sel_atom))) cycle
      if (distances(i) == 0.0) cycle
      
      found = .false.
      do j = 1, n_lipids
        if (atoms(i)%n_resid == unique_resids(j)) then
          found = .true.
          exit
        end if
      end do
      
      if (.not. found) then
        n_lipids = n_lipids + 1
        unique_resids(n_lipids) = atoms(i)%n_resid
        resid_distances(n_lipids) = distances(i)
      end if
    end do
    
    ! Create indices for sorting
    allocate(resid_indices(n_lipids))
    do i = 1, n_lipids
      resid_indices(i) = i
    end do
    
    ! Sort residues by distance
    call sort_indices_by_values(resid_distances, resid_indices, n_lipids)
    
    ! Now rebuild the sorted_atoms array with all atoms from sorted residues
    atom_idx = 0
    do lipid_idx = 1, n_lipids
      ! Get the residue ID for this sorted position
      i = resid_indices(lipid_idx)
      
      ! Add all atoms from this residue
      do j = 1, n_atoms
        if (atoms(j)%n_resid == unique_resids(i)) then
          atom_idx = atom_idx + 1
          sorted_atoms(atom_idx) = atoms(j)
        end if
      end do
    end do
    
    deallocate(resid_indices, unique_resids, resid_distances)
  end subroutine sort_lipids_by_distance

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
    capacity = 100

    open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      print *, "Error opening PDB file:", trim(filename)
      ierr = 1
      return
    end if

    allocate(tmp(capacity))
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
        tmp(count)%resid = adjustl(line(18:22))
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
    real, intent(in) :: a(3), b(3), box(3)
    real :: dx, dy, dz, dist
    
    dx = abs(a(1) - b(1))
    dx = min(dx, box(1) - dx)

    dy = abs(a(2) - b(2))
    dy = min(dy, box(2) - dy)

    dz = abs(a(3) - b(3))
    dz = min(dz, box(3) - dz)

    dist = sqrt(dx**2 + dy**2 + dz**2)
  end function PBCdistance

  subroutine sort_heads(atoms, n_atoms, box, sel_atom, uplw)
    type(atom), intent(in) :: atoms(n_atoms)
    integer, intent(in) :: n_atoms
    real, intent(in) :: box(3)
    character(len=*), intent(in) :: sel_atom
    logical, intent(out) :: uplw(n_atoms)
    integer :: i, count
    real :: membrane_center

    uplw = .false.
    
    ! Calculate the actual membrane center from selection atoms
    membrane_center = 0.0
    count = 0
    do i = 1, n_atoms
      if (trim(adjustl(atoms(i)%atom)) == trim(adjustl(sel_atom))) then
        membrane_center = membrane_center + atoms(i)%z
        count = count + 1
      end if
    end do
    
    if (count > 0) then
      membrane_center = membrane_center / real(count)
    else
      membrane_center = box(3) / 2.0
    end if
    
    do i = 1, n_atoms
      if (trim(adjustl(atoms(i)%atom)) == trim(adjustl(sel_atom))) then
        if (atoms(i)%z >= membrane_center) then
          uplw(i) = .true.
        end if
      end if
    end do
  end subroutine sort_heads

  subroutine sort_lipids_by_leaflet(atoms, natoms, uplw, upper_leaflet, lower_leaflet, n_upper, n_lower)
    type(atom), intent(in) :: atoms(natoms)
    integer, intent(in) :: natoms
    logical, intent(in) :: uplw(natoms)
    type(atom), allocatable, intent(out) :: upper_leaflet(:), lower_leaflet(:)
    integer, intent(out) :: n_upper, n_lower
    integer :: i, j, k, up_idx, low_idx
    integer, allocatable :: processed_resids(:)
    integer :: n_processed
    logical :: already_processed, is_upper
    type(atom), allocatable :: temp_upper(:), temp_lower(:)

    ! Allocate temporary arrays with maximum possible size
    allocate(temp_upper(natoms))
    allocate(temp_lower(natoms))
    allocate(processed_resids(natoms))
    
    processed_resids = 0
    n_processed = 0
    up_idx = 0
    low_idx = 0

    ! Process each unique residue
    do i = 1, natoms
      already_processed = .false.
      do j = 1, n_processed
        if (atoms(i)%n_resid == processed_resids(j)) then
          already_processed = .true.
          exit
        end if
      end do

      if (.not. already_processed) then
        n_processed = n_processed + 1
        processed_resids(n_processed) = atoms(i)%n_resid

        ! Determine if this residue is in upper leaflet by finding any atom with uplw=.true.
        is_upper = .false.
        do k = 1, natoms
          if (atoms(k)%n_resid == atoms(i)%n_resid .and. uplw(k)) then
            is_upper = .true.
            exit
          end if
        end do

        ! Add all atoms of this residue to appropriate leaflet
        do j = 1, natoms
          if (atoms(j)%n_resid == atoms(i)%n_resid) then
            if (is_upper) then
              up_idx = up_idx + 1
              temp_upper(up_idx) = atoms(j)
            else
              low_idx = low_idx + 1
              temp_lower(low_idx) = atoms(j)
            end if
          end if
        end do
      end if
    end do

    ! Allocate output arrays with correct sizes
    n_upper = up_idx
    n_lower = low_idx
    allocate(upper_leaflet(n_upper))
    allocate(lower_leaflet(n_lower))
    
    ! Copy data
    upper_leaflet(1:n_upper) = temp_upper(1:n_upper)
    lower_leaflet(1:n_lower) = temp_lower(1:n_lower)

    ! Cleanup
    deallocate(temp_upper, temp_lower, processed_resids)
  end subroutine sort_lipids_by_leaflet

  subroutine geometric_center(atoms, n_atoms, sel_atom, center)
    type(atom), intent(in) :: atoms(n_atoms)
    integer, intent(in) :: n_atoms
    character(len=*), intent(in) :: sel_atom
    real, intent(out) :: center(3)
    integer :: i, count

    center = 0.0
    count = 0

    do i = 1, n_atoms
      if (trim(atoms(i)%atom) == trim(sel_atom)) then
        center(1) = center(1) + atoms(i)%x
        center(2) = center(2) + atoms(i)%y
        center(3) = center(3) + atoms(i)%z
        count = count + 1
      end if
    end do

    if (count > 0) then
      center = center / real(count)
    end if
  end subroutine geometric_center

  subroutine write_partition_by_residues(filename, atoms, n_atoms, n_residues, frame_num)
    implicit none
    character(len=*), intent(in) :: filename
    type(atom), intent(in) :: atoms(n_atoms)
    integer, intent(in) :: n_atoms, n_residues, frame_num
    integer :: file_unit, i, j, ios, resid_count, current_resid
    logical :: new_residue
    integer, allocatable :: seen_resids(:)
    
    open(newunit=file_unit, file=filename, status='unknown', position='append', action='write', iostat=ios)
    if (ios /= 0) then
      print *, "Error opening file:", trim(filename)
      return
    end if

    write(file_unit, '(A,I5)') 'MODEL ', frame_num

    allocate(seen_resids(n_residues))
    seen_resids = 0
    resid_count = 0

    ! Write atoms from first n_residues unique residues
    do i = 1, n_atoms
      current_resid = atoms(i)%n_resid
      
      ! Check if this is a new residue
      new_residue = .true.
      do j = 1, resid_count
        if (seen_resids(j) == current_resid) then
          new_residue = .false.
          exit
        end if
      end do
      
      ! If new residue, increment counter
      if (new_residue) then
        resid_count = resid_count + 1
        if (resid_count > n_residues) exit
        seen_resids(resid_count) = current_resid
      end if
      
      ! Write atom if we're still within the residue limit
      if (resid_count <= n_residues) then
        write(file_unit, '(A6,I5,1X,A4,1X,A4,1X,A1,I4,A1,3X,3F8.3)') &
          'ATOM  ', i , trim(adjustl(atoms(i)%atom)), trim(adjustl(atoms(i)%resid)), &
          trim(adjustl(atoms(i)%ident)), atoms(i)%n_resid, trim(adjustl(atoms(i)%code)), &
          atoms(i)%x, atoms(i)%y, atoms(i)%z
      end if

    
    if (i < n_atoms) then
      if (atoms(i+1)%n_resid /= current_resid .or. i == n_atoms) then
        write(file_unit, '(A)') 'TER'
      else
        write(file_unit, '(A)') 'TER'
      end if
    end if
    
    end do
    
    write(file_unit, '(A)') 'ENDMDL'
    deallocate(seen_resids)
    close(file_unit)
  end subroutine write_partition_by_residues

  subroutine write_combined_partition(filename, upper_atoms, n_upper, lower_atoms, n_lower, n_residues, frame_num, box, center_flag)
    implicit none
    character(len=*), intent(in) :: filename
    type(atom), intent(in) :: upper_atoms(n_upper), lower_atoms(n_lower)
    integer, intent(in) :: n_upper, n_lower, n_residues, frame_num
    real, intent(in) :: box(3)
    logical, intent(in) :: center_flag
    integer :: file_unit, i, j, ios, resid_count, current_resid, atom_counter
    logical :: new_residue
    integer, allocatable :: seen_resids(:)
    type(atom), allocatable :: combined_atoms(:)
    integer :: total_atoms
    real(8) :: box8(3)
    
    ! Combine upper and lower atoms into single array
    total_atoms = n_upper + n_lower
    allocate(combined_atoms(total_atoms))
    combined_atoms(1:n_upper) = upper_atoms(1:n_upper)
    combined_atoms(n_upper+1:total_atoms) = lower_atoms(1:n_lower)
    
    ! Apply centering if flag is set
    if (center_flag) then
      box8 = real(box, 8)
      call center_cluster_geom(combined_atoms, total_atoms, box8)
    end if
    
    open(newunit=file_unit, file=filename, status='unknown', position='append', action='write', iostat=ios)
    if (ios /= 0) then
      print *, "Error opening file:", trim(filename)
      deallocate(combined_atoms)
      return
    end if

    write(file_unit, '(A,I5)') 'MODEL ', frame_num

    allocate(seen_resids(n_residues * 2))
    seen_resids = 0
    resid_count = 0
    atom_counter = 0

    ! Write atoms from upper leaflet first (first n_residues unique residues)
    do i = 1, n_upper
      current_resid = combined_atoms(i)%n_resid
      
      new_residue = .true.
      do j = 1, resid_count
        if (seen_resids(j) == current_resid) then
          new_residue = .false.
          exit
        end if
      end do
      
      if (new_residue) then
        resid_count = resid_count + 1
        if (resid_count > n_residues) exit
        seen_resids(resid_count) = current_resid
      end if
      
      if (resid_count <= n_residues) then
        atom_counter = atom_counter + 1
        write(file_unit, '(A6,I5,1X,A4,1X,A4,1X,A1,I4,A1,3X,3F8.3)') &
          'ATOM  ', atom_counter, trim(adjustl(combined_atoms(i)%atom)), trim(adjustl(combined_atoms(i)%resid)), &
          trim(adjustl(combined_atoms(i)%ident)), combined_atoms(i)%n_resid, trim(adjustl(combined_atoms(i)%code)), &
          combined_atoms(i)%x, combined_atoms(i)%y, combined_atoms(i)%z
      end if
    end do

    ! Reset for lower leaflet
    resid_count = 0
    
    ! Write atoms from lower leaflet (first n_residues unique residues)
    do i = 1, n_lower
      current_resid = combined_atoms(n_upper + i)%n_resid
      
      new_residue = .true.
      do j = 1, resid_count
        if (seen_resids(j) == current_resid) then
          new_residue = .false.
          exit
        end if
      end do
      
      if (new_residue) then
        resid_count = resid_count + 1
        if (resid_count > n_residues) exit
        seen_resids(resid_count) = current_resid
      end if
      
      if (resid_count <= n_residues) then
        atom_counter = atom_counter + 1
        write(file_unit, '(A6,I5,1X,A4,1X,A4,1X,A1,I4,A1,3X,3F8.3)') &
          'ATOM  ', atom_counter, trim(adjustl(combined_atoms(n_upper + i)%atom)), trim(adjustl(combined_atoms(n_upper + i)%resid)), &
          trim(adjustl(combined_atoms(n_upper + i)%ident)), combined_atoms(n_upper + i)%n_resid, trim(adjustl(combined_atoms(n_upper + i)%code)), &
          combined_atoms(n_upper + i)%x, combined_atoms(n_upper + i)%y, combined_atoms(n_upper + i)%z
      end if
    end do

    if (i < n_lower .or. i < n_upper) then
        if (lower_atoms(i+1)%n_resid /= current_resid .or. upper_atoms(i+1)%n_resid /=current_resid .or. i == n_upper) then
          write(file_unit, '(A)') 'TER'
      else
        write(file_unit, '(A)') 'TER'
      end if
    end if
    
    write(file_unit, '(A)') 'ENDMDL'
    deallocate(seen_resids)
    deallocate(combined_atoms)
    close(file_unit)
  end subroutine write_combined_partition
  
  subroutine center_cluster_geom(atoms, natoms, box)
    !----------------------------------------------------------
    ! Center a molecular cluster in the simulation box by:
    ! 1. Making molecules whole across periodic boundaries
    ! 2. Computing geometric centroid
    ! 3. Shifting cluster to box center
    ! 4. Wrapping coordinates back into primary box [0, box)
    !
    ! Assumes: atoms are ordered by residue
    !----------------------------------------------------------
    implicit none

    type(atom), intent(inout) :: atoms(:)
    integer, intent(in) :: natoms
    real(8), intent(in) :: box(3)

    integer :: i, j, ires, ref_idx
    real(8) :: centroid(3), shift(3), dr(3)

    ! ------------------------------------------------
    ! 1. Make molecules whole across PBC
    ! ------------------------------------------------
    i = 1
    do while (i <= natoms)
       ires = atoms(i)%n_resid
       ref_idx = i  ! First atom of this residue

       ! Unwrap all subsequent atoms of same residue relative to reference
       j = i + 1
       do while (j <= natoms .and. atoms(j)%n_resid == ires)
          ! Minimum image convention
          dr(1) = atoms(j)%x - atoms(ref_idx)%x
          dr(2) = atoms(j)%y - atoms(ref_idx)%y
          dr(3) = atoms(j)%z - atoms(ref_idx)%z

          dr(:) = dr(:) - box(:) * dnint(dr(:) / box(:))

          atoms(j)%x = atoms(ref_idx)%x + dr(1)
          atoms(j)%y = atoms(ref_idx)%y + dr(2)
          atoms(j)%z = atoms(ref_idx)%z + dr(3)

          j = j + 1
       end do

       i = j  ! Move to next residue
    end do

    ! ------------------------------------------------
    ! 2. Compute geometric centroid
    ! ------------------------------------------------
    centroid(:) = 0.0d0
    do i = 1, natoms
       centroid(1) = centroid(1) + atoms(i)%x
       centroid(2) = centroid(2) + atoms(i)%y
       centroid(3) = centroid(3) + atoms(i)%z
    end do
    centroid(:) = centroid(:) / real(natoms, 8)

    ! ------------------------------------------------
    ! 3. Shift cluster to box center
    ! ------------------------------------------------
    shift(:) = 0.5d0 * box(:) - centroid(:)

    do i = 1, natoms
       atoms(i)%x = atoms(i)%x + shift(1)
       atoms(i)%y = atoms(i)%y + shift(2)
       atoms(i)%z = atoms(i)%z + shift(3)
    end do

    ! ------------------------------------------------
    ! 4. Wrap atoms back into primary box [0, box)
    ! ------------------------------------------------
    do i = 1, natoms
       atoms(i)%x = modulo(atoms(i)%x, box(1))
       atoms(i)%y = modulo(atoms(i)%y, box(2))
       atoms(i)%z = modulo(atoms(i)%z, box(3))
    end do

  end subroutine center_cluster_geom

  subroutine progressBar(progress)
    implicit none
    real, intent(in) :: progress
    integer :: PBWIDTH, lpad, rpad
    character(len=60) :: PBSTR, CTPBSTR

    PBWIDTH = 60
    PBSTR = "||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||"

    lpad = max(0, min(PBWIDTH, int(progress * PBWIDTH)))
    rpad = PBWIDTH - lpad

    CTPBSTR = PBSTR(1:lpad)
    if (rpad > 0) CTPBSTR(lpad+1:lpad+rpad) = ' '

    write(*,'(a,a,f5.1,a)', advance="no") char(13), ' Progress: ', progress*100, '% ['
    write(*,"(A)", advance="no") CTPBSTR
    write(*,"(A)", advance="no") "]"
    flush(6)
  end subroutine progressBar

  
  subroutine help()
      print *, ""
      print *, "=============================================================="
      print *, "                  CACTUS MEMBRANE SORTING"
      print *, "=============================================================="
      print *, ""
      print *, " Description:"
      print *, "   This program analyzes lipid bilayer systems from molecular"
      print *, "   dynamics trajectories. It partitions lipids into subsets"
      print *, "   based on their distance from a reference group (e.g., a"
      print *, "   membrane protein) and outputs sorted PDB files for each"
      print *, "   leaflet and partition size."
      print *, ""
      print *, "--------------------------------------------------------------"
      print *, " Usage:"
      print *, "   sort_membrane -f <trajectory> -s <structure>"
      print *, "                 -sel <atom> -ref <atom>"
      print *, "                 -partitions <n1,n2,n3,...>"
      print *, "                 -o <output_prefix>"
      print *, ""
      print *, " Example:"
      print *, "   ./sort_membrane -f traj.pdb -s structure.pdb -sel P -ref CA"
      print *, "                   -partitions 10,32,64 -o lipid_sort"
      print *, ""
      print *, "   ./sort_membrane -f traj.xtc -s structure.pdb -sel P -ref CA"
      print *, "                   -partitions 10,32,64 -o lipid_sort"
      print *, ""
      print *, "--------------------------------------------------------------"
      print *, " Required Arguments:"
      print *, "   -f <file>          Trajectory file (.pdb or .xtc)"
      print *, "                      Must contain multiple MODEL frames if PDB."
      print *, ""
      print *, "   -s <file>          Structure file (.pdb)"
      print *, "                      Used to read atom and residue definitions."
      print *, ""
      print *, "   -sel <atom>        Selection atom name for lipids"
      print *, "                      Typically 'P' for phosphates in phospholipids."
      print *, ""
      print *, "   -ref <atom>        Reference atom name for the protein center"
      print *, "                      Usually 'CA' for protein alpha carbons."
      print *, ""
      print *, "   -partitions <list> Comma-separated residue counts defining"
      print *, "                      how many lipids to include in each partition."
      print *, "                      Example: '-partitions 10,32,64'"
      print *, ""
      print *, "   -sep               Output Upper and Lower leaflet lipids in"
      print *, "                      different files"
      print *, ""
      print *, "   -o <prefix>        Output file prefix for generated PDBs."
      print *, "                      Example: '-o sorted_output'" 
      print *, ""
      print *, "--------------------------------------------------------------"
      print *, " Optional Arguments:"
      print *, "   -h, --help         Print this detailed help message and exit."
      print *, ""
      print *, "   -center            Apply geometric centering to fix molecules"
      print *, "                      split across periodic boundaries. Makes"
      print *, "                      molecules whole and centers the cluster"
      print *, "                      in the simulation box."
      print *, ""
      print *, "--------------------------------------------------------------"
      print *, " Output:"
      print *, ""
      print *, "   For each frame and each partition size N, the program writes:"
      print *, "     <prefix>_Combined_LN.pdb"
      print *, "   Each file contains the first N lipid residues sorted by"
      print *, "   proximity to the reference group"
      print *, ""
      print *, "   if -sep:"
      print *, "   For each frame and each partition size N, the program writes:"
      print *, "     <prefix>_Upper_LN.pdb"
      print *, "     <prefix>_Lower_LN.pdb"
      print *, "   Each file contains the first N lipid residues sorted by"
      print *, "   proximity to the reference group, separated by leaflet."
      print *, ""
      print *, "   Multiple frames are written as PDB MODEL entries."
      print *, ""
      print *, "--------------------------------------------------------------"
      print *, " Notes:"
      print *, "   * Protein residues (those containing the -ref atom) are"
      print *, "     automatically excluded from analysis."
      print *, ""
      print *, "   * Periodic boundary conditions are applied to compute"
      print *, "     distances correctly across box edges."
      print *, ""
      print *, "   * The program can handle either PDB or XTC trajectories."
      print *, "     XTC support requires libgmxfort and libxdrfile."
      print *, ""
      print *, "   * Use -center flag to fix molecules broken by periodic"
      print *, """                                     "
      print *, "     boundaries. Recommended for visualizing output structures."
      print *, ""
      print *, "   * Progress is displayed as a percentage for multi-frame runs."
      print *, ""
      print *, "--------------------------------------------------------------"
      print *, " Example Workflow:"
      print *, "   1. Prepare structure and trajectory files (e.g., from GROMACS)."
      print *, "   2. Compile the program using the provided Makefile."
      print *, "   3. Run the command as in the example above."
      print *, "   4. Inspect generated PDBs to analyze lipid distributions."
      print *, ""
      print *, "--------------------------------------------------------------"
      print *, " Author:  Stochastic Cactus"
      print *, " License: GPL 2.0"
      print *, "=============================================================="
      print *, ""
  end subroutine help

  subroutine get_arguments(traj, structure, sel_atom, ref_atom, output_prefix, partitions, n_partitions, sep, center_flag)
    character(len=200), intent(out) :: traj, structure, sel_atom, ref_atom, output_prefix
    integer, allocatable, intent(out) :: partitions(:)
    integer, intent(out) :: n_partitions
    logical, intent(out) :: sep, center_flag
    character(len=200) :: arg, part_str
    integer :: i, nargs, ios, comma_pos, start_pos

    sep = .false.
    center_flag = .false.

    nargs = command_argument_count()

    if (nargs == 0) then
      call help()
      stop
    end if

    i = 1
    do while (i <= nargs)
      call get_command_argument(i, arg)

      select case(trim(arg))
        case("-h", "--help")
          call help()
          stop

        case("-f")
          call get_command_argument(i+1, traj)
          i = i + 2

        case("-s")
          call get_command_argument(i+1, structure)
          i = i + 2

        case("-sel")
          call get_command_argument(i+1, sel_atom)
          i = i + 2

        case("-ref")
          call get_command_argument(i+1, ref_atom)
          i = i + 2

        case("-o")
          call get_command_argument(i+1, output_prefix)
          i = i + 2

        case("-sep")
          i = i + 1
          sep = .true.

        case("-center")
          i = i + 1
          center_flag = .true.

        case("-partitions")
          call get_command_argument(i+1, part_str)
          ! Parse comma-separated integers
          n_partitions = 1
          do comma_pos = 1, len_trim(part_str)
            if (part_str(comma_pos:comma_pos) == ',') n_partitions = n_partitions + 1
          end do

          allocate(partitions(n_partitions))
          start_pos = 1
          do comma_pos = 1, n_partitions
            if (comma_pos < n_partitions) then
              read(part_str(start_pos:index(part_str(start_pos:), ',')+start_pos-2), *, iostat=ios) partitions(comma_pos)
              start_pos = index(part_str(start_pos:), ',') + start_pos
            else
              read(part_str(start_pos:), *, iostat=ios) partitions(comma_pos)
            end if
          end do
          i = i + 2

        case default
          print *, "Unknown option: ", trim(arg)
          call help()
          stop
      end select
    end do
  end subroutine get_arguments

end module tools


program MEMBRANE_SORTING
  use tools
  use gmxfort_trajectory
  use gmxfort_utils
  implicit none

  integer :: i, frame, n_atoms, ierr, ios, k
  integer :: n_upper, n_lower, n_partitions
  integer, allocatable :: partitions(:)
  real :: box(3), full_box(3,3)
  real, allocatable :: upper_distances(:), lower_distances(:)
  real :: ref_center(3), coords(3)
  character(len=200) :: traj, structure, sel_atom, ref_atom, output_prefix, traj_type
  character(len=256) :: line, filename
  logical, allocatable :: uplw(:)
  type(atom), allocatable :: atoms(:), sorted_upper(:), sorted_lower(:)
  type(atom), allocatable :: upper_leaflet(:), lower_leaflet(:)
  type(atom), allocatable :: temp_upper(:), temp_lower(:)
  integer, allocatable :: protein_resids(:)
  integer :: unit, i_atom, mindex, j, n_protein_resids, filtered_upper, filtered_lower
  integer :: file_size, traj_frames
  logical :: next_frame, is_new, is_protein, separated, center_flag
  type(Trajectory) :: trj

  ! Get command line arguments
  call get_arguments(traj, structure, sel_atom, ref_atom, output_prefix, partitions, n_partitions, separated, center_flag)

  print *, "Loading structure from: ", trim(structure)
  call load_pdb_structure(structure, atoms, n_atoms, ierr)
  if (ierr /= 0) stop 'Failed to load PDB structure.'

  print *, "Processing trajectory: ", trim(traj)
  print *, "Selection atom: ", trim(sel_atom)
  print *, "Reference atom: ", trim(ref_atom)
  print *, "Number of atoms: ", n_atoms

  ! Allocate working arrays
  allocate(uplw(n_atoms))

  ! Determine trajectory type and open
  if (index(traj, '.xtc') > 0) then
    traj_type = 'xtc'
    call trj%open(traj)
    traj_frames = trj%NFRAMES
    file_size = traj_frames
    print *, "XTC trajectory detected. Total frames: ", traj_frames
  else if (index(traj, '.pdb') > 0) then
    traj_type = 'pdb'
    open(newunit=unit, file=traj, status='old', action='read', iostat=ios)
    if (ios /= 0) stop 'Error opening trajectory file'
    inquire(unit, size=file_size)
    print *, "PDB trajectory detected."
  else
    stop 'Unknown trajectory format. Use .pdb or .xtc'
  end if

  frame = 0
  ierr = 0

  ! Main loop
  do while (ierr >= 0)
    frame = frame + 1
    i_atom = 0
    next_frame = .false.
    box = 0.0

    ! Read frame based on trajectory type
    if (traj_type == 'pdb') then
      do while (.not. next_frame)
        read(unit, '(A)', iostat=ierr) line
        if (ierr /= 0) exit

        if (line(1:6) == 'ATOM  ') then
          i_atom = i_atom + 1
          if (i_atom > n_atoms) exit

          read(line(31:38), *) atoms(i_atom)%x
          read(line(39:46), *) atoms(i_atom)%y
          read(line(47:54), *) atoms(i_atom)%z

        else if (line(1:6) == 'CRYST1') then
          read(line(7:15), *) box(1)
          read(line(16:24), *) box(2)
          read(line(25:33), *) box(3)

        else if (line(1:6) == 'ENDMDL' .or. line(1:3) == 'END') then
          next_frame = .true.
        end if
      end do

      if (ierr < 0 .and. i_atom == 0) exit

    else if (traj_type == 'xtc') then
      ierr = trj%read_next(1)
      if (ierr < 0) exit

      i_atom = trj%natoms()
      if (i_atom /= n_atoms) then
        print *, "Warning: XTC atom count mismatch. Expected:", n_atoms, "Got:", i_atom
      end if

      ! Read coordinates from XTC and convert nm to Angstroms
      do k = 1, min(i_atom, n_atoms)

        coords(:) = trj%x(1, k) * 10.0

        atoms(k)%x = coords(1)
        atoms(k)%y = coords(2)
        atoms(k)%z = coords(3)
      end do

      ! Get box dimensions and convert to Angstroms
      full_box = trj%box(1)
      box(1) = sqrt(full_box(1,1)**2 + full_box(1,2)**2 + full_box(1,3)**2) * 10.0
      box(2) = sqrt(full_box(2,1)**2 + full_box(2,2)**2 + full_box(2,3)**2) * 10.0
      box(3) = sqrt(full_box(3,1)**2 + full_box(3,2)**2 + full_box(3,3)**2) * 10.0
    end if

    ! Calculate geometric center of reference atoms (e.g., CA for peptide backbone)
    call geometric_center(atoms, n_atoms, ref_atom, ref_center)

    ! Identify leaflets BEFORE sorting by distance
    call sort_heads(atoms, n_atoms, box, sel_atom, uplw)

    ! Separate into leaflets first (this will include protein if it has sel_atom)
    call sort_lipids_by_leaflet(atoms, n_atoms, uplw, upper_leaflet, lower_leaflet, n_upper, n_lower)

    ! Filter out protein/peptide residues (residues that contain ref_atom)
    ! Build list of protein residue IDs
    allocate(protein_resids(n_atoms))
    n_protein_resids = 0
    do i = 1, n_atoms
      if (trim(atoms(i)%atom) == trim(ref_atom)) then
        is_new = .true.
        do j = 1, n_protein_resids
          if (protein_resids(j) == atoms(i)%n_resid) then
            is_new = .false.
            exit
          end if
        end do
        if (is_new) then
          n_protein_resids = n_protein_resids + 1
          protein_resids(n_protein_resids) = atoms(i)%n_resid
        end if
      end if
    end do

    ! Filter upper leaflet
    allocate(temp_upper(n_upper))
    filtered_upper = 0
    do i = 1, n_upper
      is_protein = .false.
      do j = 1, n_protein_resids
        if (upper_leaflet(i)%n_resid == protein_resids(j)) then
          is_protein = .true.
          exit
        end if
      end do
      if (.not. is_protein) then
        filtered_upper = filtered_upper + 1
        temp_upper(filtered_upper) = upper_leaflet(i)
      end if
    end do
    deallocate(upper_leaflet)
    allocate(upper_leaflet(filtered_upper))
    upper_leaflet = temp_upper(1:filtered_upper)
    n_upper = filtered_upper
    deallocate(temp_upper)

    ! Filter lower leaflet
    allocate(temp_lower(n_lower))
    filtered_lower = 0
    do i = 1, n_lower
      is_protein = .false.
      do j = 1, n_protein_resids
        if (lower_leaflet(i)%n_resid == protein_resids(j)) then
          is_protein = .true.
          exit
        end if
      end do
      if (.not. is_protein) then
        filtered_lower = filtered_lower + 1
        temp_lower(filtered_lower) = lower_leaflet(i)
      end if
    end do
    deallocate(lower_leaflet)
    allocate(lower_leaflet(filtered_lower))
    lower_leaflet = temp_lower(1:filtered_lower)
    n_lower = filtered_lower
    deallocate(temp_lower)
    deallocate(protein_resids)

    ! Calculate distances for upper leaflet
    allocate(upper_distances(n_upper))
    do i = 1, n_upper
      if (trim(upper_leaflet(i)%atom) == trim(sel_atom)) then
        coords(1) = upper_leaflet(i)%x
        coords(2) = upper_leaflet(i)%y
        coords(3) = upper_leaflet(i)%z
        upper_distances(i) = PBCdistance(coords, ref_center, box)
      else
        upper_distances(i) = 0.0
      end if
    end do

    ! Calculate distances for lower leaflet
    allocate(lower_distances(n_lower))
    do i = 1, n_lower
      if (trim(lower_leaflet(i)%atom) == trim(sel_atom)) then
        coords(1) = lower_leaflet(i)%x
        coords(2) = lower_leaflet(i)%y
        coords(3) = lower_leaflet(i)%z
        lower_distances(i) = PBCdistance(coords, ref_center, box)
      else
        lower_distances(i) = 0.0
      end if
    end do

    ! Sort each leaflet independently by distance
    allocate(sorted_upper(n_upper))
    allocate(sorted_lower(n_lower))
    call sort_lipids_by_distance(upper_leaflet, n_upper, upper_distances, sel_atom, sorted_upper)
    call sort_lipids_by_distance(lower_leaflet, n_lower, lower_distances, sel_atom, sorted_lower)

    ! Write partitions (first N residues from each leaflet)
    do i = 1, n_partitions
    ! Upper leaflet

      if (separated) then

        write(filename, '(A,"_Upper_L",I0,".pdb")') trim(output_prefix), partitions(i)
        call write_partition_by_residues(filename, sorted_upper, n_upper, partitions(i), frame)

        ! Lower leaflet
        write(filename, '(A,"_Lower_L",I0,".pdb")') trim(output_prefix), partitions(i)
        call write_partition_by_residues(filename, sorted_lower, n_lower, partitions(i), frame)
      end if
      ! Combined leaflets
      if (.not. separated) then
        write(filename, '(A,"_Combined_L",I0,".pdb")') trim(output_prefix), partitions(i)
        call write_combined_partition(filename, sorted_upper, n_upper, sorted_lower, n_lower, partitions(i), frame, box, center_flag)
      end if
    end do

    ! Cleanup frame-specific allocations
    deallocate(upper_leaflet, lower_leaflet)
    deallocate(upper_distances, lower_distances)
    deallocate(sorted_upper, sorted_lower)

    ! Progress bar
    if (traj_type == 'xtc') then
      call progressBar(real(frame) / real(traj_frames))
      if (frame >= traj_frames) ierr = -1
    else
      call progressBar(real(frame) / 100.0)  ! Adjust for PDB if frame count unknown
    end if
  end do

  print *, ""
  print *, "Processing complete. Frames processed: ", frame - 1

  ! Cleanup
  if (traj_type == 'pdb') then
    close(unit)
  else if (traj_type == 'xtc') then
    call trj%close()
  end if

  deallocate(atoms, uplw)
  if (allocated(partitions)) deallocate(partitions)

end program MEMBRANE_SORTING
