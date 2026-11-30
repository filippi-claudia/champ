module orbitals_qmckl_mod

contains

subroutine orbitals_qmckl(x,rvec_en,r_en)

    use orbval, only: ddorb, dorb, nadorb, orb
    use precision_kinds, only: dp
    use slater, only: norb
    use system, only: ncent_tot, nelec
    use m_backflow, only: ibackflow, d2orb

    use const
    use error, only: fatal_error
    use vmc_mod, only: nwftypeorb
    use qmckl_data

    implicit none

    integer(qmckl_context) :: context

    real(dp), allocatable :: mo_vgl_qmckl(:,:,:)
    real(dp), allocatable :: mo_hessian_qmckl(:,:,:,:)
    integer :: rc, ictx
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

    ictx = qmckl_orbital_roles
    do k = 1, nwftypeorb
        context = qmckl_ctx(ictx, qmckl_wf_offset+k)
        ! get number MO's
        rc = qmckl_get_mo_basis_mo_num(context, n8)
        if (rc /= QMCKL_SUCCESS) then
            print *, 'Error getting mo_num from QMCkl'
            stop
        end if

        allocate(mo_vgl_qmckl(n8, 5, nelec))
        ! Send electron coordinates to QMCkl to compute the MOs at these positions
        rc = qmckl_set_point(context, 'N', nelec*1_8, x, nelec*3_8)
        if (rc /= QMCKL_SUCCESS) then
            print *, 'Error setting electron coordinates in QMCkl'
            stop
        end if

        ! Compute the MOs
        rc = qmckl_get_mo_basis_mo_vgl_inplace(context, mo_vgl_qmckl, n8*nelec*5_8)

        if (rc /= QMCKL_SUCCESS) then
            print *, 'Error getting MOs from QMCkl'
            stop
        end if

        ! pass computed qmckl orbitals back to champ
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
            rc = qmckl_get_mo_basis_mo_hessian(context, mo_hessian_qmckl, n8*nelec*9_8)
            if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl MO Hessian')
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
    enddo

return
end

subroutine orbitalse_qmckl(iel,x,rvec_en,r_en,iflag)

    use multislatern, only: ddorbn, dorbn, orbn
    use precision_kinds, only: dp
    use slater, only: norb
    use system, only: ncent_tot, nelec

    use error, only: fatal_error
    use vmc_mod, only: nwftypeorb
    use qmckl_data


    implicit none

    integer(qmckl_context) :: context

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

    ictx = 1
    if (iflag > 0) ictx = qmckl_orbital_roles
    do k = 1, nwftypeorb
        context = qmckl_ctx(ictx, qmckl_wf_offset+k)
        rc = qmckl_get_mo_basis_mo_num(context, n8)
        if (rc /= QMCKL_SUCCESS) then
            print *, 'Error getting mo_num from QMCkl'
            stop
        end if

        ! set one electron coordinates
        rc = qmckl_set_point(context, 'N', 1_8, x(1:3,iel), 3_8)
        if (rc /= QMCKL_SUCCESS) then
            print *, 'Error setting electron coords orbitalse'
            call qmckl_last_error(context,err_message,1024*1_8)
            print *, trim(err_message)
            call abort()
        end if

        allocate(mo_vgl_qmckl(n8, 5))

        ! Compute the MOs
        rc = qmckl_get_mo_basis_mo_vgl_inplace(context, mo_vgl_qmckl, n8*5_8)

        if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl single-electron MOs')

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
    enddo

return
end

subroutine orbitalse_qmckl_bf(x,indices, iflag)

    use precision_kinds, only: dp
    use slater, only: norb
    use system, only: ncent_tot, nelec
    use m_backflow, only: orbn_bf, dorbn_bf
    use orbval, only: orb, dorb
    use error, only: fatal_error
    use vmc_mod, only: nwftypeorb
    use qmckl_data


    implicit none

    integer(qmckl_context) :: context

    integer :: iflag, iorb, ictx, k, i

    real(dp), dimension(3,*) :: x

    real(dp), allocatable :: mo_vgl_qmckl(:,:,:)
    integer, dimension(nelec) :: indices
    real(dp), allocatable :: new_coords(:,:)
    integer :: rc, points, idx
    integer*8 :: n8
    character*(1024) :: err_message = ''

    ictx = 1
    if (iflag > 0) ictx = qmckl_orbital_roles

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

    do k = 1, nwftypeorb
        context = qmckl_ctx(ictx, qmckl_wf_offset+k)
        rc = qmckl_get_mo_basis_mo_num(context, n8)
        if (rc /= QMCKL_SUCCESS) then
            print *, 'Error getting mo_num from QMCkl'
            stop
        end if

        ! set one electron coordinates
        rc = qmckl_set_point(context, 'N', points*1_8, new_coords, points*3_8)
        if (rc /= QMCKL_SUCCESS) then
            print *, 'Error setting electron coords orbitalse'
            call qmckl_last_error(context,err_message,1024*1_8)
            print *, trim(err_message)
            call abort()
        end if

        allocate(mo_vgl_qmckl(n8, 5, points))

        ! Compute the MOs
        rc = qmckl_get_mo_basis_mo_vgl_inplace(context, mo_vgl_qmckl, points*n8*5_8)

        if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl backflow MOs')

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
    enddo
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
    rc = qmckl_set_point(qmckl_ctx(ictx, qmckl_wf_offset+iwforb), 'N', nxquad*1_8, xquad, nxquad*3_8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'orbitals quad Error setting electron coordinates in QMCkl'
        print *, "nxquad", nxquad
        stop
    end if

    rc = qmckl_get_mo_basis_mo_num(qmckl_ctx(ictx, qmckl_wf_offset+iwforb), n8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'orbitals quad Error getting mo_num from QMCkl'
        print *, "n8", n8
        stop
    end if

    if(iforce_analy.gt.0) then

        if (ictx .eq. 2) then
           rc = qmckl_set_point(qmckl_ctx(1, qmckl_wf_offset+iwforb), 'N', nxquad*1_8, xquad, nxquad*3_8)
           if (rc /= QMCKL_SUCCESS) then
              stop
           end if
        end if

        rc = qmckl_get_forces_mo_value_inplace(qmckl_ctx(1, qmckl_wf_offset+iwforb), da_orbn, nxquad*norb*3_8*ncent_tot)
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
    rc = qmckl_get_mo_basis_mo_value_inplace(qmckl_ctx(ictx, qmckl_wf_offset+iwforb), mo_qmckl, nxquad*n8)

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
    rc = qmckl_set_point(qmckl_ctx(ictx, qmckl_wf_offset+iwforb), 'N', points*1_8, new_coords, points*3_8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'orbitals quad Error setting electron coordinates in QMCkl'
        stop
    end if


    rc = qmckl_get_mo_basis_mo_num(qmckl_ctx(ictx, qmckl_wf_offset+iwforb), n8)
    if (rc /= QMCKL_SUCCESS) then
        print *, 'orbitals quad Error getting mo_num from QMCkl'
        print *, "n8", n8
        stop
    end if


    allocate(mo_qmckl(n8, points))

    ! Compute the MOs
    rc = qmckl_get_mo_basis_mo_value_inplace(qmckl_ctx(ictx, qmckl_wf_offset+iwforb), mo_qmckl, points*n8)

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

subroutine orbitals_init_qmckl(context, role, iwf)

    use coefs, only: nbasis
    use error, only: fatal_error
    use orbval, only: nadorb
    use precision_kinds, only: dp
    use pseudo, only: nloc
    use qmckl_data
    use slater, only: coef, norb
    use system, only: iwctype, ncent, znuc
    use vmc_mod, only: norb_tot

    implicit none

    integer(qmckl_context), intent(in) :: context
    integer, intent(in) :: role, iwf
    integer(qmckl_exit_code) :: rc
    integer(8) :: mo_num
    integer :: norb_keep, k
    integer, allocatable :: keep(:)
    real(dp) :: nucl_fitcusp_radius(ncent)
    real(dp), parameter :: a_cusp = 1.74891d0, b_cusp = 0.126057d0

    rc = qmckl_set_numprec_precision(context, 53)
    if (rc /= QMCKL_SUCCESS) call fatal_error('QMCkl could not set orbital precision')

    rc = qmckl_get_mo_basis_mo_num(context, mo_num)
    if (rc /= QMCKL_SUCCESS .or. mo_num /= norb_tot) &
        call fatal_error('QMCkl MO count does not match CHAMP')

    rc = qmckl_set_mo_basis_coefficient(context, coef(:,:,iwf), nbasis*norb_tot*1_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('QMCkl could not set orbital coefficients')

    norb_keep = norb
    if (role == 2) norb_keep = min(norb+nadorb, norb_tot)
    if (norb_keep < mo_num) then
        allocate(keep(mo_num), source=0)
        keep(:norb_keep) = 1
        rc = qmckl_mo_basis_select_mo(context, keep, mo_num)
        if (rc /= QMCKL_SUCCESS) call fatal_error('QMCkl could not select orbitals')
    endif

    if (nloc == 0) then
        do k = 1, ncent
            nucl_fitcusp_radius(k) = 0.d0
            if (znuc(iwctype(k)) >= 5.d-1) nucl_fitcusp_radius(k) = 1.d0/(a_cusp*znuc(iwctype(k))+b_cusp)
        enddo
        rc = qmckl_set_mo_basis_r_cusp(context, nucl_fitcusp_radius, int(ncent,8))
        if (rc /= QMCKL_SUCCESS) call fatal_error('QMCkl could not set orbital cusp parameters')
    endif

end subroutine orbitals_init_qmckl

end module
