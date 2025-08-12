module diffusion_solver_optimized
  implicit none
  integer, parameter :: s_grid_size = 1000  ! ~100,000 interior points (316x316 = 99,856)
  integer, parameter :: ngrid = s_grid_size + 2
  integer, parameter :: nsteps = 10000
  
  ! Pre-compute constants - optimized for large grid
  double precision, parameter :: alpha = 1.0d0
  double precision, parameter :: dx2_inv = 1.0d0  ! 1/(dx*dx)
  double precision, parameter :: dy2_inv = 1.0d0  ! 1/(dy*dy)  
  double precision, parameter :: dt = 0.1d0  ! Match basic solver and Cython
  double precision, parameter :: dt_alpha = dt * alpha
  double precision, parameter :: dt_alpha_dx2 = dt_alpha * dx2_inv
  double precision, parameter :: dt_alpha_dy2 = dt_alpha * dy2_inv
  double precision, parameter :: center_factor = 1.0d0 - 2.0d0 * (dt_alpha_dx2 + dt_alpha_dy2)

contains

  subroutine solve_field_explicit_optimized(T_left, T_top, T_right, T_bottom, S_global, T_final)
    implicit none
    double precision, intent(in) :: T_left, T_top, T_right, T_bottom
    double precision, intent(in) :: S_global(ngrid, ngrid)
    double precision, intent(out) :: T_final(ngrid, ngrid)
    
    ! Use explicit array declarations for better optimization
    double precision :: T(ngrid, ngrid), T_new(ngrid, ngrid)
    integer :: i, j, n
    double precision :: t_center, t_neighbors, s_contrib
    
    ! Initialize arrays
    T = 0.0d0
    T(1,:) = T_top
    T(ngrid,:) = T_bottom  
    T(:,1) = T_left
    T(:,ngrid) = T_right

    ! Main computation
    do n = 1, nsteps
      do i = 2, ngrid-1
        !DIR$ VECTOR ALWAYS
        do j = 2, ngrid-1
          t_center = T(i,j)
          t_neighbors = dt_alpha_dx2 * (T(i-1,j) + T(i+1,j)) + &
                       dt_alpha_dy2 * (T(i,j-1) + T(i,j+1))
          s_contrib = dt * S_global(i,j)
          T_new(i,j) = center_factor * t_center + t_neighbors + s_contrib
        end do
      end do

      ! Boundary updates
      T_new(1,:) = T_top
      T_new(ngrid,:) = T_bottom
      T_new(:,1) = T_left  
      T_new(:,ngrid) = T_right

      ! Array swap - compiler should optimize this

      T = T_new
    end do

    T_final = T
  end subroutine solve_field_explicit_optimized

end module diffusion_solver_optimized