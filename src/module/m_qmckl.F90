!> @brief QMCkl library interface for quantum chemistry kernels.
!> @author Edgar Landinez
!> @author Emiel Slootman
!> @author Anthony Scemama
!> @date 2025
!>
!> @details This file conditionally includes the QMCkl Fortran interface when the
!> QMCkl library is found during compilation. QMCkl is a library providing high-performance
!> implementations of quantum chemistry kernels for quantum Monte Carlo calculations.
!>
!> The QMCkl library provides:
!> - Optimized orbital calculations
!> - Jastrow factor computations
!> - Distance and derivative calculations
!> - Platform-specific optimizations (SIMD, GPU)
!>
!> @note This file requires the QMCKL_FOUND preprocessor flag to be defined
!> during compilation to include the QMCkl interface and enable functionality.
!>
!> @see https://github.com/TREX-CoE/qmckl for more information about QMCkl.

#ifdef QMCKL_FOUND
#include "qmckl_f.F90"
#endif

!> @brief Module for QMCkl context management and configuration.
!> @author Edgar Landinez
!> @author Emiel Slootman
!> @author Anthony Scemama
!> @date 2025
!>
!> @details This module manages QMCkl computation contexts and configuration flags.
!> Each MPI rank owns contexts for its orbital and Jastrow parameter sets.
!> When QMCkl is not available, it provides stub definitions for compatibility.
module qmckl_data
#ifdef QMCKL_FOUND

  use qmckl
  
  implicit none

  !> Context role, then parameter set within each correlated geometry.
  !> Orbital roles come first (occupied, then occupied + virtual if needed).
  !> The Jastrow role, when enabled, is last.
  integer(qmckl_context), allocatable :: qmckl_ctx(:,:)
  integer :: qmckl_no_ctx = 0
  integer :: qmckl_orbital_roles = 0
  integer :: qmckl_wf_stride = 0
  integer :: qmckl_wf_offset = 0

  !> Flag to enable QMCkl-based orbital calculations.
  logical                :: use_qmckl_orbitals = .True.

  !> Flag to enable QMCkl-based Jastrow factor calculations.
  logical                :: use_qmckl_jastrow = .True.

  save

contains

  subroutine destroy_qmckl_contexts()
    use error, only: fatal_error
    integer :: role, iwf
    integer(qmckl_exit_code) :: rc

    if (.not. allocated(qmckl_ctx)) return
    do iwf = 1, size(qmckl_ctx, 2)
      do role = 1, size(qmckl_ctx, 1)
        if (qmckl_ctx(role, iwf) == QMCKL_NULL_CONTEXT) cycle
        rc = qmckl_context_destroy(qmckl_ctx(role, iwf))
        if (rc /= QMCKL_SUCCESS) call fatal_error('Error destroying a QMCkl context')
      enddo
    enddo
    deallocate(qmckl_ctx)
    qmckl_no_ctx = 0
    qmckl_orbital_roles = 0
    qmckl_wf_stride = 0
    qmckl_wf_offset = 0
  end subroutine

#else

  implicit none

  !> QMCkl success return code (stub when library not available).
  integer :: QMCKL_SUCCESS = 0

  !> Flag indicating QMCkl orbitals are disabled (library not available).
  logical :: use_qmckl_orbitals = .False.

  !> Flag indicating QMCkl Jastrow is disabled (library not available).
  logical :: use_qmckl_jastrow = .False.

  save

#endif
end module

