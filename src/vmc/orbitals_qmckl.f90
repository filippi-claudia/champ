module orbitals_qmckl_mod

contains

subroutine orbitals_qmckl(x,rvec_en,r_en)

    use orbval, only: ddorb, dorb, nadorb, orb
    use precision_kinds, only: dp
    use slater, only: norb
    use system, only: ncent_tot, nelec
    use m_backflow, only: ibackflow, d2orb
    use multiple_geo, only: iwf, nforce

    use const
    use qmckl_data

    implicit none

    real(dp), allocatable :: mo_vgl_qmckl(:,:,:)
    real(dp), allocatable :: mo_hessian_qmckl(:,:,:,:)
    integer :: rc, ictx
    integer(qmckl_context) :: ctx
    integer*8 :: n8
    real(dp), dimension(3,nelec) :: xqmckl
    real(dp), dimension(3,nelec) :: xelec
    real(dp), allocatable :: ao_vgl_qmckl(:,:,:)
    real(dp), allocatable :: ao_qmckl(:,:,:)
    integer*8 :: na8, i_image, ivgl, i_basis, i_elec
    real(dp), dimension(3) :: r_image
    real(dp) :: rnorm
    character*(1024) :: err_message = ''

    integer :: i, iorb, k, m

    real(dp), dimension(3,*) :: x
    real(dp), dimension(3,nelec,ncent_tot) :: rvec_en
    real(dp), dimension(nelec,ncent_tot) :: r_en

    if (use_qmckl_jastrow) then
        ictx = qmckl_no_ctx-1
    else
        ictx = qmckl_no_ctx
    end if
    ctx = qmckl_ctx(ictx)

    ! Trial wave functions of the correlated-sampling test run have their own contexts
    if (use_qmckl_orbitals_corsamp.and.nforce.gt.1.and.iwf.gt.1) ctx = qmckl_ctx_wf(iwf)

    ! get number MO's
    rc = qmckl_get_mo_basis_mo_num(ctx, n8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'Error getting mo_num from QMCkl'
        stop
    end if

    allocate(mo_vgl_qmckl(n8, 5, nelec))
    ! Send electron coordinates to QMCkl to compute the MOs at these positions
    rc = qmckl_set_point(ctx, 'N', nelec*1_8, x, nelec*3_8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'Error setting electron coordinates in QMCkl'
        stop
    end if

    ! Compute the MOs
    rc = qmckl_get_mo_basis_mo_vgl_inplace(ctx, mo_vgl_qmckl, n8*nelec*5_8)

    if (rc /= QMCKL_SUCCESS) then
        print *, 'Error getting MOs from QMCkl'
        stop
    end if

    ! pass computed qmckl orbitals back to champ
    k=1 ! until state specific orbitals can be used
    do i=1,nelec
        do iorb=1,norb+nadorb
            orb  (  i,iorb,k) = mo_vgl_qmckl(iorb,1,i)
            dorb (iorb,i,1,k) = mo_vgl_qmckl(iorb,2,i)
            dorb (iorb,i,2,k) = mo_vgl_qmckl(iorb,3,i)
            dorb (iorb,i,3,k) = mo_vgl_qmckl(iorb,4,i)
            ddorb(  iorb,i,k) = mo_vgl_qmckl(iorb,5,i)
        end do
    end do


    if (ibackflow.gt.0) then
        allocate(mo_hessian_qmckl(n8, 3, nelec, 3))
        rc = qmckl_get_mo_basis_mo_hessian(ctx, mo_hessian_qmckl, n8*nelec*9_8)
        k=1 ! until state specific orbitals can be used
        do m=1,3
            do i=1,nelec
                do iorb=1,norb+nadorb
                    d2orb(1,m,iorb,i,k) = mo_hessian_qmckl(iorb,1,i,m)
                    d2orb(2,m,iorb,i,k) = mo_hessian_qmckl(iorb,2,i,m)
                    d2orb(3,m,iorb,i,k) = mo_hessian_qmckl(iorb,3,i,m)
                end do
            end do
        end do

        deallocate(mo_hessian_qmckl)
    endif

    deallocate(mo_vgl_qmckl)
return
end

subroutine orbitalse_qmckl(iel,x,rvec_en,r_en,iflag)

    use multislatern, only: ddorbn, dorbn, orbn
    use precision_kinds, only: dp
    use slater, only: norb
    use system, only: ncent_tot, nelec

    use qmckl_data


    implicit none

    integer :: h, iel, iflag, iorb, ictx, k

    real(dp), dimension(3,*) :: x
    real(dp), dimension(3,nelec,ncent_tot) :: rvec_en
    real(dp), dimension(nelec,ncent_tot) :: r_en

    real(dp), allocatable :: mo_vgl_qmckl(:,:)
    integer :: rc
    integer*8 :: n8, na8, i_image, ivgl, i_basis
    character*(1024) :: err_message = ''
    real(dp), allocatable :: ao_vgl_qmckl(:,:,:)
    real(dp), allocatable :: ao_qmckl(:,:)
    real(dp), dimension(3) :: xiel
    real(dp) :: rnorm

    if (iflag .eq. 0) then
        ictx = 1
    else
        ictx = 2
    end if

    rc = qmckl_get_mo_basis_mo_num(qmckl_ctx(ictx), n8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'Error getting mo_num from QMCkl'
        stop
    end if

    ! set one electron coordinates
    rc = qmckl_set_point(qmckl_ctx(ictx), 'N', 1_8, x(1:3,iel), 3_8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'Error setting electron coords orbitalse'
        call qmckl_last_error(qmckl_ctx(ictx),err_message,1024*1_8)
        print *, trim(err_message)
        call abort()
    end if

    allocate(mo_vgl_qmckl(n8, 5))

    ! Compute the MOs
    rc = qmckl_get_mo_basis_mo_vgl_inplace(qmckl_ctx(ictx), mo_vgl_qmckl, n8*5_8)

    k=1  ! until state-specific orbitals can use QMCKL

    if(iflag.gt.0) then
        do iorb=1,norb
            orbn(iorb,k)=mo_vgl_qmckl(iorb,1)
            dorbn(iorb,1,k)=mo_vgl_qmckl(iorb,2)
            dorbn(iorb,2,k)=mo_vgl_qmckl(iorb,3)
            dorbn(iorb,3,k)=mo_vgl_qmckl(iorb,4)
            ddorbn(iorb,k)=mo_vgl_qmckl(iorb,5)
        enddo
    else
        do iorb=1,norb
            orbn(iorb,k)=mo_vgl_qmckl(iorb,1)
            dorbn(iorb,1,k)=mo_vgl_qmckl(iorb,2)
            dorbn(iorb,2,k)=mo_vgl_qmckl(iorb,3)
            dorbn(iorb,3,k)=mo_vgl_qmckl(iorb,4)
        enddo
    endif

    deallocate(mo_vgl_qmckl)
return
end

subroutine orbitalse_qmckl_bf(x,indices, iflag)

    use precision_kinds, only: dp
    use slater, only: norb
    use system, only: ncent_tot, nelec
    use m_backflow, only: orbn_bf, dorbn_bf
    use orbval, only: orb, dorb
    use qmckl_data


    implicit none

    integer :: iflag, iorb, ictx, k, i

    real(dp), dimension(3,*) :: x

    real(dp), allocatable :: mo_vgl_qmckl(:,:,:)
    integer, dimension(nelec) :: indices
    real(dp), allocatable :: new_coords(:,:)
    integer :: rc, points, idx
    integer*8 :: n8
    character*(1024) :: err_message = ''

    if (iflag .eq. 0) then
        ictx = 1
    else
        ictx = 2
    end if

    points = 0
    do i = 1, nelec
       if (indices(i) .gt. 0) points = points + 1
    end do

    allocate(new_coords(3,points))

    idx = 0
    do i = 1, nelec
       if (indices(i) .gt. 0) then
          idx = idx + 1
          new_coords(:,idx) = x(:,i)
       end if
    end do

    rc = qmckl_get_mo_basis_mo_num(qmckl_ctx(ictx), n8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'Error getting mo_num from QMCkl'
        stop
    end if

    ! set one electron coordinates
    rc = qmckl_set_point(qmckl_ctx(ictx), 'N', points*1_8, new_coords, points*3_8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'Error setting electron coords orbitalse'
        call qmckl_last_error(qmckl_ctx(ictx),err_message,1024*1_8)
        print *, trim(err_message)
        call abort()
    end if

    allocate(mo_vgl_qmckl(n8, 5, points))

    ! Compute the MOs
    rc = qmckl_get_mo_basis_mo_vgl_inplace(qmckl_ctx(ictx), mo_vgl_qmckl, points*n8*5_8)

    k=1  ! until state-specific orbitals can use QMCKL

    idx = 0
    do i = 1, nelec
       if (indices(i) .gt. 0) then
          idx = idx + 1
          do iorb=1,norb
            orbn_bf(i,iorb,k) = mo_vgl_qmckl(iorb,1,idx)
            dorbn_bf(iorb,i,1,k) = mo_vgl_qmckl(iorb,2,idx)
            dorbn_bf(iorb,i,2,k) = mo_vgl_qmckl(iorb,3,idx)
            dorbn_bf(iorb,i,3,k) = mo_vgl_qmckl(iorb,4,idx)
          enddo
       else
          do iorb=1,norb
            orbn_bf(i,iorb,k) = orb(i,iorb,k)
            dorbn_bf(iorb,i,1,k) = dorb(iorb,i,1,k)
            dorbn_bf(iorb,i,2,k) = dorb(iorb,i,2,k)
            dorbn_bf(iorb,i,3,k) = dorb(iorb,i,3,k)
          enddo
       endif
    end do

    deallocate(mo_vgl_qmckl)
    deallocate(new_coords)
return
end


subroutine orbitals_quad_qmckl(nxquad,xquad,rvec_en,r_en,orbn,dorbn,da_orbn,iwforb)

    use m_force_analytic, only: iforce_analy
    use multiple_geo, only: iwf
    use optwf_control, only: ioptorb
    use optwf_control, only: method
    use orbval,  only: nadorb
    use phifun,  only: dphin,n0_ibasis,n0_ic,n0_nbasis,phin
    use precision_kinds, only: dp
    use qua,     only: nquad
    use slater,  only: coef,norb
    use sr_mod,  only: i_sr_rescale
    use system,  only: iwctype,ncent,ncent_tot,nelec
    use vmc_mod, only: norb_tot, nwftypeorb
    use error,   only: fatal_error
    use contrl_file, only: ounit

    use qmckl_data

    implicit none

    integer :: ic, iel, ier, ii, iq, ictx
    integer :: iorb, k, m, m0, nxquad, iwforb
    integer :: nadorb_sav

    real(dp), dimension(3,*) :: xquad
    real(dp), dimension(nquad*nelec*2, ncent_tot) :: r_en
    real(dp), dimension(3,nquad*nelec*2, ncent_tot) :: rvec_en
    real(dp), dimension(norb_tot, *) :: orbn
    real(dp), dimension(norb_tot, nquad*nelec*2, 3) :: dorbn
    real(dp), dimension(norb,3,nxquad,ncent_tot) :: da_orbn
    real(dp), dimension(:,:,:,:),allocatable :: da_orbn_temp
    real(dp), dimension(3) :: dtmp
    real(dp) :: ddtmp

    real(dp), allocatable :: mo_qmckl(:,:)
    integer :: rc
    real(dp), allocatable :: ao_qmckl(:,:,:)
    real(dp), allocatable :: ao_vgl_qmckl(:,:,:)
    integer*8 :: n8, na8, i_image, ivgl, i_basis
    character*(1024) :: err_message = ''
    real(dp), allocatable :: xqmckl(:,:)
    real(dp), allocatable :: xqmckl_i(:,:)
    real(dp) :: rnorm
    real(dp), dimension(3) :: r_image

    nadorb_sav=nadorb

    ictx = 2

    if(ioptorb.eq.0.or.(method(1:3).ne.'lin'.and.i_sr_rescale.eq.0)) then
       ictx=1
       nadorb = 0
    end if



    ! Send electron coordinates to QMCkl to compute the MOs at these positions
    rc = qmckl_set_point(qmckl_ctx(ictx), 'N', nxquad*1_8, xquad, nxquad*3_8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'orbitals quad Error setting electron coordinates in QMCkl'
        print *, "nxquad", nxquad
        stop
    end if

    rc = qmckl_get_mo_basis_mo_num(qmckl_ctx(ictx), n8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'orbitals quad Error getting mo_num from QMCkl'
        print *, "n8", n8
        stop
    end if

    if(iforce_analy.gt.0) then

        if (ictx .eq. 2) then
           rc = qmckl_set_point(qmckl_ctx(1), 'N', nxquad*1_8, xquad, nxquad*3_8)
           if (rc /= QMCKL_SUCCESS) then
              stop
           end if
        end if

        rc = qmckl_get_forces_mo_value_inplace(qmckl_ctx(1), da_orbn, nxquad*norb*3_8*ncent_tot)
        if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl MO forces.')

        dorbn(1:norb,1:nxquad,1:3) = 0.d0
        do ic=1,ncent
            do iq=1,nxquad
                do k =1,3
                    do iorb=1,norb
                        dorbn(iorb,iq,k)=dorbn(iorb,iq,k)-da_orbn(iorb,k,iq,ic)
                    enddo
                enddo
            enddo
        enddo

    endif

    allocate(mo_qmckl(n8, nxquad))

    ! Compute the MOs
    rc = qmckl_get_mo_basis_mo_value_inplace(qmckl_ctx(ictx), mo_qmckl, nxquad*n8)

    if (rc /= QMCKL_SUCCESS) then
        print *, 'Error orbitals quad getting MOs from QMCkl'
        stop
    end if

    orbn(1:norb+nadorb,1:nxquad) = mo_qmckl(1:norb+nadorb,1:nxquad)

    deallocate(mo_qmckl)

    nadorb = nadorb_sav
return
end

subroutine orbitals_quad_bf_qmckl(nxquad,xquad,orbn,iwforb,indices)


    use m_force_analytic, only: iforce_analy
    use multiple_geo, only: iwf
    use optwf_control, only: ioptorb
    use optwf_control, only: method
    use orbval,  only: nadorb
    use phifun,  only: dphin,n0_ibasis,n0_ic,n0_nbasis,phin
    use precision_kinds, only: dp
    use qua,     only: nquad
    use slater,  only: coef,norb
    use sr_mod,  only: i_sr_rescale
    use system,  only: iwctype,ncent,ncent_tot,nelec
    use vmc_mod, only: norb_tot, nwftypeorb
    use error,   only: fatal_error
    use contrl_file, only: ounit
    use backflow_mod, only: backflow
    use orbval, only: orb

    use qmckl_data

    implicit none

    integer :: ic, ider, iq, i, ictx, nxquad, idx, ii
    integer :: iorb, k, m, m0, iwforb
    integer :: nadorb_sav

    real(dp), dimension(3,nxquad) :: xquad
    real(dp), dimension(norb_tot, nxquad) :: orbn
    integer, dimension(nxquad) :: indices
    real(dp), allocatable :: mo_qmckl(:,:), new_coords(:,:)
    integer :: rc, points
    integer*8 :: n8
    character*(1024) :: err_message = ''

    nadorb_sav=nadorb

    ictx = 2

    if(ioptorb.eq.0.or.(method(1:3).ne.'lin'.and.i_sr_rescale.eq.0)) then
       ictx=1
       nadorb = 0
    end if

    points = 0
    do i = 1, nxquad
       if (indices(i) .gt. 0) points = points + 1
    end do

    allocate(new_coords(3,points))

    idx = 0
    do i = 1, nxquad
       if (indices(i) .gt. 0) then
          idx = idx + 1
          new_coords(:,idx) = xquad(:,i)
       end if
    end do




    ! Send electron coordinates to QMCkl to compute the MOs at these positions
    rc = qmckl_set_point(qmckl_ctx(ictx), 'N', points*1_8, new_coords, points*3_8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'orbitals quad Error setting electron coordinates in QMCkl'
        stop
    end if


    rc = qmckl_get_mo_basis_mo_num(qmckl_ctx(ictx), n8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'orbitals quad Error getting mo_num from QMCkl'
        print *, "n8", n8
        stop
    end if


    allocate(mo_qmckl(n8, points))

    ! Compute the MOs
    rc = qmckl_get_mo_basis_mo_value_inplace(qmckl_ctx(ictx), mo_qmckl, points*n8)

    if (rc /= QMCKL_SUCCESS) then
        print *, 'Error orbitals quad getting MOs from QMCkl'
        stop
    end if

    idx = 0
    do i = 1, nxquad
       if (indices(i) .gt. 0) then
          idx = idx + 1
          !orbn(1:norb+nadorb,i) = mo_qmckl(1:norb+nadorb,idx)
            do iorb=1,norb
                orbn(iorb,i) = mo_qmckl(iorb,idx)
            end do
       else
          !orbn(1:norb+nadorb,i) = orb(modulo(i-1, nelec)+1,1:norb+nadorb,iwforb)
            ii = modulo(i-1, nelec)+1
            do iorb=1,norb
                orbn(iorb,i) = orb(ii,iorb,iwforb)
            end do
       endif
    end do


    deallocate(mo_qmckl)
    deallocate(new_coords)

    nadorb = nadorb_sav

return
end

subroutine orbitals_init_qmckl(update_coef)

    use qmckl_data
    use slater,  only: norb, coef
    use system,  only: ncent, znuc, iwctype
    use orbval,  only: nadorb
    use vmc_mod, only: norb_tot
    use precision_kinds, only: dp
    use coefs,   only: nbasis
    use pseudo,  only: nloc
    use contrl_file, only: ounit
    use error,   only: fatal_error

    implicit none

    integer(qmckl_exit_code)   :: rc
    integer*8                  :: n8
    integer*8                  :: ncheck, ictx, ictx_lim
    integer*8                  :: norb_qmckl(qmckl_no_ctx_max)
    integer, allocatable       :: keep(:)
    character*(1024)           :: err_message = ''
    integer                    :: k
  
    logical                    :: do_nucl_fitcusp
    real(dp), allocatable      :: nucl_fitcusp_radius(:)
    character(len=100)         :: int_format     = '(A, T40, ":: ", T50, I0)'
    character(len=100)         :: array_format   = '(A, "(",I0,")", T40, ":: ", T42, F25.16)'
    logical                    :: update_coef

    if (use_qmckl_jastrow) then
        ictx_lim = qmckl_no_ctx-1
    else
        ictx_lim = qmckl_no_ctx
    end if

    do ictx = 1, ictx_lim
        rc = qmckl_set_numprec_precision(qmckl_ctx(ictx), 53) ! 24
        if (rc .ne. QMCKL_SUCCESS) call fatal_error('INPUT: QMCkl error: Unable to set precision')
    end do

    write(ounit, *) " QMCkl precision set to 53 bits"


    do ictx=1,ictx_lim
        rc = qmckl_get_mo_basis_mo_num(qmckl_ctx(ictx), n8)
        if (rc /= QMCKL_SUCCESS) call fatal_error('INPUT: QMCkl getting mo_num from trexio file')

        write(ounit,int_format) "QMCkl number mo found", n8
        if(n8.ne.norb_tot) call fatal_error('INPUT: QMCkl getting wrong number of orbitals')
        
! overwrite coef if loaded from a file (otherwise, the same trexio coef are passed to QMCkl)
       if (update_coef) then
          rc = qmckl_set_mo_basis_coefficient(qmckl_ctx(ictx), coef(:,:, 1), nbasis*norb_tot*1_8)
          if (rc /= QMCKL_SUCCESS) call fatal_error('INPUT: QMCkl setting orbital coefficients')
       end if
    enddo

    n8 = norb_tot*1_8

    allocate(keep(n8))

    ! maximum mo's number to occupied in determinants and for optimization
    norb_qmckl(1)=norb
    norb_qmckl(2)=norb+nadorb
    norb_qmckl(2)=min(norb_qmckl(2),norb_tot) ! perhaps done before

    do ictx=1,ictx_lim

      if (n8 > norb_qmckl(ictx)) then

       ! selecting range of orbitals to compute qith QMCkl
       keep(1:norb_qmckl(ictx)) = 1
       keep((norb_qmckl(ictx)+1):n8) = 0

       rc = qmckl_mo_basis_select_mo(qmckl_ctx(ictx), keep, n8)
       if (rc /= QMCKL_SUCCESS) write(ounit,*) 'Error 01 selecting MOs in verify orbitals'

       ! getting new number of orbitals to be computed
       rc = qmckl_get_mo_basis_mo_num(qmckl_ctx(ictx), ncheck)
       if (rc /= QMCKL_SUCCESS) call fatal_error('INPUT: QMCkl mo_num from verify orbitals')
       write(ounit,int_format) "QMCkl number of orbitals after mo's selec", ncheck
       write(ounit,int_format) "QMCkl norb_qmckl after mo's selec", norb_qmckl(ictx)

       if (ncheck /= norb_qmckl(ictx)) call fatal_error('INPUT: Problem in MO selection in QMCkl verify orb')
      endif

    enddo
    ! deallocate keep
    deallocate(keep)

    if(nloc.eq.0) then
      allocate(nucl_fitcusp_radius(ncent))
      do_nucl_fitcusp = .true.

      if(.not. do_nucl_fitcusp) then
         nucl_fitcusp_radius = 0.d0
       else
        call qmckl_fitcusp_radii(nucl_fitcusp_radius)
        do k=1,ncent
          write(ounit, array_format) "Radius fit cusps for atom", k, nucl_fitcusp_radius(k)
        enddo

        do ictx=1,ictx_lim
          write(ounit, *) "Context for QMCKl set mo basis r cusp  ", qmckl_ctx(ictx)
          rc = qmckl_set_mo_basis_r_cusp(qmckl_ctx(ictx),dble(nucl_fitcusp_radius(:)), int(ncent,8))
          write(ounit, *) "Status QMCKl set mo basis r cusp  ", rc

          if (rc /= QMCKL_SUCCESS) call fatal_error('PARSER: QMCkl error: Unable to set cusp parameters')
        enddo
      endif
    endif

return
end
!------------------------------------------------------------------------------------
!> Radii of the QMCkl MO nuclear-cusp fit, one per atom; zero for dummy atoms.
subroutine qmckl_fitcusp_radii(radius)

    use precision_kinds, only: dp
    use system,  only: ncent, znuc, iwctype

    implicit none

    real(dp), intent(out) :: radius(ncent)
    real(dp), parameter   :: a_cusp = 1.74891d0
    real(dp), parameter   :: b_cusp = 0.126057d0
    integer               :: k

    do k=1,ncent
      radius(k) = 1.d0/(a_cusp*znuc(iwctype(k))+b_cusp)
      ! Avoid dummy atoms
      if (znuc(iwctype(k)) < 5.d-1) radius(k) = 0.d0
    enddo

return
end
!------------------------------------------------------------------------------------
!> Create one orbital context per trial wave function 2..qmckl_no_wf_corsamp of the
!> correlated-sampling test run of the linear method (multiple_adiag). Each is a deep
!> copy of the context used for full orbital evaluations (same MO selection and
!> cusp radii); its coefficients are set by orbitals_qmckl_corsamp_sync.
subroutine orbitals_qmckl_corsamp_init

    use contrl_file, only: ounit
    use error,   only: fatal_error
    use qmckl_data

    implicit none

    integer :: ictx, k

    if (use_qmckl_jastrow) then
        ictx = qmckl_no_ctx-1
    else
        ictx = qmckl_no_ctx
    end if

    do k=2,qmckl_no_wf_corsamp
      qmckl_ctx_wf(k) = qmckl_context_copy(qmckl_ctx(ictx))
      if (qmckl_ctx_wf(k) == QMCKL_NULL_CONTEXT) &
        call fatal_error('INPUT: QMCkl error: Unable to copy orbital context for correlated sampling')
      write(ounit,'(a,i2,a,i20)') " QMCkl orbital context for correlated-sampling wave function", k, " : ", qmckl_ctx_wf(k)
    enddo

return
end
!------------------------------------------------------------------------------------
!> Load MO coefficients coef(:,:,iwf_coef) into QMCkl context ctx and refit the
!> nuclear cusp for them. The context keeps its MO selection (the first mo_num MOs).
subroutine orbitals_qmckl_set_coef(ctx, iwf_coef)

    use coefs,   only: nbasis
    use error,   only: fatal_error
    use inputflags, only: scalecoef
    use precision_kinds, only: dp
    use pseudo,  only: nloc
    use slater,  only: coef
    use system,  only: ncent
    use qmckl_data

    implicit none

    integer(qmckl_context), intent(in) :: ctx
    integer, intent(in)                :: iwf_coef

    integer(qmckl_exit_code) :: rc
    integer*8                :: n8
    real(dp), allocatable    :: coef_qmckl(:,:)
    real(dp), allocatable    :: radius(:)

    rc = qmckl_get_mo_basis_mo_num(ctx, n8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('QMCkl error: getting mo_num for coefficient update')

    ! QMCkl holds the unscaled coefficients of the selected MOs, as in update_trexio_orbitals
    allocate(coef_qmckl(nbasis, n8))
    coef_qmckl(:,:) = coef(1:nbasis, 1:n8, iwf_coef)/scalecoef
    rc = qmckl_set_mo_basis_coefficient(ctx, coef_qmckl, nbasis*n8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('QMCkl error: setting MO coefficients')
    deallocate(coef_qmckl)

    ! The cusp-fit parameters depend on the coefficients: setting the radii recomputes them
    if (nloc.eq.0) then
      allocate(radius(ncent))
      call qmckl_fitcusp_radii(radius)
      rc = qmckl_set_mo_basis_r_cusp(ctx, radius, int(ncent,8))
      if (rc /= QMCKL_SUCCESS) call fatal_error('QMCkl error: refitting MO cusp parameters')
      deallocate(radius)
    endif

return
end
!------------------------------------------------------------------------------------
!> Make the QMCkl orbital contexts hold the current coefficients of wave functions
!> 1..nwf: coef(:,:,1) in the regular orbital contexts, coef(:,:,k) in qmckl_ctx_wf(k).
!> Call whenever the coefficients changed without update_trexio_orbitals, before sampling.
subroutine orbitals_qmckl_corsamp_sync(nwf)

    use error,   only: fatal_error
    use qmckl_data

    implicit none

    integer, intent(in) :: nwf
    integer             :: ictx, ictx_lim, k

    if (.not.use_qmckl_orbitals) return
    if (nwf.gt.1.and..not.use_qmckl_orbitals_corsamp) &
      call fatal_error('QMCkl error: no orbital contexts for correlated-sampling wave functions')
    if (nwf.gt.qmckl_no_wf_corsamp) call fatal_error('QMCkl error: too many correlated-sampling wave functions')

    if (use_qmckl_jastrow) then
        ictx_lim = qmckl_no_ctx-1
    else
        ictx_lim = qmckl_no_ctx
    end if

    do ictx=1,ictx_lim
      call orbitals_qmckl_set_coef(qmckl_ctx(ictx), 1)
    enddo
    do k=2,nwf
      call orbitals_qmckl_set_coef(qmckl_ctx_wf(k), k)
    enddo

return
end

end module
