program main_advanced
  use diffusion_solver_optimized
  implicit none

  double precision :: T_left, T_top, T_right, T_bottom
  double precision, allocatable :: S_global(:,:), T_final(:,:)
  integer :: c0_offset
  integer(8) :: start_count, end_count, count_rate
  double precision :: elapsed_time
  integer :: total_points

  ! Calculate total grid points
  total_points = (s_grid_size) * (s_grid_size)
  
  ! Boundary Conditions
  T_left = 100.0d0
  T_top = 100.0d0
  T_right = 100.0d0
  T_bottom = 100.0d0

  ! Allocate arrays - this will be much larger now!
  print '(A,I0,A)', "Allocating arrays for ", total_points, " grid points..."
  if (.not.allocated(S_global)) allocate(S_global(ngrid, ngrid))
  if (.not.allocated(T_final)) allocate(T_final(ngrid, ngrid))

  ! Initialize source
  S_global = 0.0d0
  c0_offset = ngrid / 2
  S_global(c0_offset:c0_offset+1, c0_offset:c0_offset+1) = 100.0d0

  print '(A)', "Starting diffusion solver..."
  print '(A,I0,A,I0)', "Grid size: ", s_grid_size, "x", s_grid_size
  print '(A,I0)', "Total interior points: ", total_points
  print '(A,I0)', "Time steps: ", nsteps

  ! Time the Diffusion Solver using wall clock time
  call system_clock(start_count, count_rate)
  call solve_field_explicit_optimized(T_left, T_top, T_right, T_bottom, S_global, T_final)
  call system_clock(end_count)
  elapsed_time = real(end_count - start_count) / real(count_rate)

  print *, "Center Temperature: ", T_final(ngrid/2, ngrid/2)
  print '(A,F10.6)', "Wall clock time (seconds): ", elapsed_time
  print '(A,F10.2)', "Performance: ", real(total_points * nsteps) / (elapsed_time * 1.0e6), " million points/second"

  deallocate(S_global)
  deallocate(T_final)
end program main_advanced