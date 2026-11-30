module jastrow_qmckl_mod
    
contains

subroutine jastrow_init_qmckl(context, iwf)

    use bparm,   only: nocuspb,nspin2b
    use jastrow, only: norda,nordb,nordc,a4,b,c,scalek
    use jastrow4_mod, only: nterms4
    use precision_kinds, only: dp
    use scale_dist_mod, only: scale_dist2,switch_scale2
    use system,  only: iwctype,ncent,nelec,nctype
    use error,   only: fatal_error
    use contrl_file,    only: ounit
    use qmckl_data

    implicit none
    integer :: i
    integer(qmckl_context), intent(in) :: context
    integer, intent(in) :: iwf
    integer(qmckl_exit_code) :: rc
    integer*8 :: itypes(ncent)
    integer*8 :: dimc, norda_l, nordb_l
    real(dp) :: scalek_en(nctype)
    real(dp) :: x(3, nelec)

    x = 0.d0

    if(nocuspb.eq.0) then
      rc = qmckl_set_jastrow_champ_spin_independent(context, 0)
      if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow spin.')
    elseif(nocuspb.eq.1) then
      rc = qmckl_set_jastrow_champ_spin_independent(context,1)
      if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow same cusp parallel/antiparallel.')
    endif     
    if(nspin2b.eq.2) then
      call fatal_error('QMCkl cannot handle nspin2b=2')
    endif

    rc = qmckl_set_electron_coord(context, 'N', 1_8, x, nelec*3_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow x-coords.')

    norda_l = max(norda, 1)
    nordb_l = max(nordb, 1)

    rc = qmckl_set_jastrow_champ_aord_num (context, norda_l*1_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow aord num.')

    rc = qmckl_set_jastrow_champ_bord_num (context, nordb_l*1_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow bord num.')

    rc = qmckl_set_jastrow_champ_cord_num (context, nordc*1_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow cord num.')

    rc = qmckl_set_jastrow_champ_type_nucl_num (context, nctype*1_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow nucl num.')

    do i = 1, ncent
        itypes(i) = int(iwctype(i),8)-1
    end do
    rc = qmckl_set_jastrow_champ_type_nucl_vector (context, itypes, ncent*1_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow nucl vec.')

    rc = qmckl_set_jastrow_champ_a_vector (context, a4(1:norda_l+1,1:nctype,iwf), (norda_l+1)*nctype)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow a vec.')

    rc = qmckl_set_jastrow_champ_b_vector (context, b(1:nordb_l+1,1,iwf), nordb_l+1)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow b vec.')
    
    if (nordc.gt.0) then
        dimc = nterms4(nordc)
        rc = qmckl_set_jastrow_champ_c_vector (context, c(1:dimc,1:nctype,iwf), dimc*nctype*1_8)
        if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow c vec.')
    endif

    rc = qmckl_set_jastrow_champ_rescale_factor_ee (context, scalek(iwf))
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow rescale ee.')

    scalek_en(:) = scalek(iwf)
    rc = qmckl_set_jastrow_champ_rescale_factor_en (context,scalek_en, nctype*1_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow rescale en.')

    rc = qmckl_set_numprec_precision(context, 53) ! 24
    if (rc .ne. QMCKL_SUCCESS) call fatal_error('INPUT: QMCkl error: Unable to set precision')

    write(ounit, *) " QMCkl precision set to 53 bits"
end subroutine

subroutine jastrow_accept_qmckl()
    use error, only: fatal_error
    use qmckl_data
    use vmc_mod, only: nwftypejas
    implicit none

    integer :: iwf
    integer(qmckl_exit_code) :: rc

    do iwf = 1, nwftypejas
        rc = qmckl_get_jastrow_champ_single_accept(qmckl_ctx(qmckl_no_ctx, qmckl_wf_offset+iwf))
        if (rc /= QMCKL_SUCCESS) call fatal_error('QMCkl could not accept the Jastrow move')
    enddo
end subroutine jastrow_accept_qmckl

!---------------------------------------------------------------------------------

    subroutine jastrow_qmckl(context,x,fjo,d2o,fsumo)

    use qmckl_data
    use jastrow4_mod, only: jastrow_factor4
    use precision_kinds, only: dp
    use system,  only: ncent,nelec
    use error,   only: fatal_error
    use m_force_analytic, only: iforce_analy
    use da_jastrow, only: da_d2j, da_j, da_vj

    implicit none

    integer(qmckl_context), intent(in) :: context
    real(dp)  :: x(3,nelec)
    real(dp), dimension(3, nelec) :: fjo
    real(dp) :: fsumo, d2o
    real(dp) :: jen(1), jee(1), jeen(1)
    real(dp) :: jen_gl(4* nelec), jee_gl(4* nelec), jeen_gl(4* nelec)
    real(dp) :: da_j_en(3,ncent), da_j_een(3,ncent)
    real(dp) :: da_vj_en(3,nelec,3,ncent), da_vj_een(nelec,3,ncent,3)
    real(dp) :: da_d2j_en(3,ncent), da_d2j_een(ncent,3)
    integer(qmckl_exit_code) :: rc

    integer :: i, k, ic, l

    do i = 1, nelec
        fjo(1,i) = 0.0d0
        fjo(2,i) = 0.0d0
        fjo(3,i) = 0.0d0
    enddo
    d2o = 0.0d0

    rc = qmckl_set_point(context, 'N', 1_8*nelec, x, 3_8*nelec)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting QMCkl Jastrow x-coords.')
    
    rc = qmckl_get_jastrow_champ_factor_ee(context, jee, 1_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-e Jastrow.')

    rc = qmckl_get_jastrow_champ_factor_en(context, jen, 1_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-n Jastrow.')

    rc = qmckl_get_jastrow_champ_factor_een(context, jeen, 1_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-e-n Jastrow.')

    fsumo = jee(1) + jen(1) + jeen(1)

    rc = qmckl_get_jastrow_champ_factor_en_gl(context, jen_gl, 1_8*4*nelec)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-n Jastrow.')
    do i = 1, nelec
        fjo(1,i) = fjo(1,i) + jen_gl(i+nelec*0)
        fjo(2,i) = fjo(2,i) + jen_gl(i+nelec*1)
        fjo(3,i) = fjo(3,i) + jen_gl(i+nelec*2)
        d2o = d2o + jen_gl(i+nelec*3)
    enddo

    rc = qmckl_get_jastrow_champ_factor_ee_gl(context, jee_gl, 1_8*4*nelec)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-e Jastrow.')
    do i = 1, nelec
        fjo(1,i) = fjo(1,i) +  jee_gl(i+nelec*0)
        fjo(2,i) = fjo(2,i) +  jee_gl(i+nelec*1)
        fjo(3,i) = fjo(3,i) +  jee_gl(i+nelec*2)
        d2o = d2o + jee_gl(i+nelec*3)
    enddo

   rc = qmckl_get_jastrow_champ_factor_een_gl(context, jeen_gl, 1_8*4*nelec)
   if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-e-n Jastrow.')
   do i = 1, nelec
       fjo(1,i) = fjo(1,i) +  jeen_gl(i+nelec*0)
       fjo(2,i) = fjo(2,i) +  jeen_gl(i+nelec*1)
       fjo(3,i) = fjo(3,i) +  jeen_gl(i+nelec*2)
       d2o = d2o + jeen_gl(i+nelec*3)
   enddo


   if (iforce_analy.eq.1) then

      rc = qmckl_get_forces_jastrow_en(context, da_j_en, ncent*3_8)
      if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-n Jastrow forces.')

      rc = qmckl_get_forces_jastrow_een(context, da_j_een, ncent*3_8)
      if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-e-n Jastrow forces.')

      rc = qmckl_get_forces_jastrow_en_g(context, da_vj_en, 3_8*nelec*ncent*3_8)
      if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-n Jastrow gradient forces.')

      rc = qmckl_get_forces_jastrow_een_g(context, da_vj_een, 3_8*nelec*ncent*3_8)
      if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-e-n Jastrow gradient forces.')

      rc = qmckl_get_forces_jastrow_en_l(context, da_d2j_en, 3_8*ncent)
      if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-n Jastrow Laplacian forces.')

      rc = qmckl_get_forces_jastrow_een_l(context, da_d2j_een, 3_8*ncent)
      if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-e-n Jastrow Laplacian forces.')

      da_j = 0.d0
      do ic=1,ncent
        do k=1,3
            da_j(k,1,1,ic) = da_j_en(k,ic)+da_j_een(k,ic)
            da_d2j(k,ic) = da_d2j_en(k,ic)+da_d2j_een(ic,k)
            do i=1,nelec
                do l=1,3
                    da_vj(k,l,i,ic)=da_vj_en(l,i,k,ic)+da_vj_een(i,l,ic,k)
                enddo
            enddo
        enddo
      enddo 

   endif

    end subroutine

!---------------------------------------------------------------------------------

    subroutine jastrowe_qmckl(context,iel,x,fjn,d2n,fsumn,iflag)

    use qmckl_data
    use jastrow4e_mod, only: jastrow4e
    use precision_kinds, only: dp
    use system,  only: nelec
    use error,   only: fatal_error

    implicit none

    integer(qmckl_context), intent(in) :: context
    integer            :: iel, iflag,i
    real(dp)  :: x(3)
    real(dp), dimension(3, *) :: fjn
    real(dp) :: fsumn, d2n
    real(dp) :: jen(1), jee(1), jeen(1)
    real(dp) :: jen_gl(4,nelec), jee_gl(4,nelec), jeen_gl(4*nelec)
    integer(qmckl_exit_code) :: rc

    do i = 1, nelec
        fjn(1,i) = 0.0d0
        fjn(2,i) = 0.0d0
        fjn(3,i) = 0.0d0
    enddo
    d2n = 0.0d0

    ! iflag
    ! 0 = value only
    ! 1 = value, gradient and laplacian
    ! 2 = value and gradient 

 
    rc = qmckl_set_single_point(context, 'N', iel*1_8, x, 3_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error setting single point.')

    rc = qmckl_get_jastrow_champ_single_en(context, jen, 1_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-n Jastrow.')

    rc = qmckl_get_jastrow_champ_single_ee(context, jee, 1_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-e Jastrow.')

    rc = qmckl_get_jastrow_champ_single_een(context, jeen, 1_8)
    if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-e-n Jastrow.')

    fsumn =  jen(1)  + jee(1) + jeen(1)

    if (iflag .ge. 1) then

        rc = qmckl_get_jastrow_champ_single_ee_gl(context, jee_gl, 1_8*4*nelec)
        if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-e Jastrow gl.')
        do i = 1, nelec
            fjn(1,i) = fjn(1,i) +  jee_gl(1,i)
            fjn(2,i) = fjn(2,i) +  jee_gl(2,i)
            fjn(3,i) = fjn(3,i) +  jee_gl(3,i)
        enddo

        rc = qmckl_get_jastrow_champ_single_en_gl(context, jen_gl, 1_8*4*nelec)
        if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-n Jastrow gl.')
        do i = 1, nelec
            fjn(1,i) = fjn(1,i) +  jen_gl(1,i)
            fjn(2,i) = fjn(2,i) +  jen_gl(2,i)
            fjn(3,i) = fjn(3,i) +  jen_gl(3,i)
        enddo
        if (iflag.eq.1) then
            rc = qmckl_get_jastrow_champ_single_een_gl(context, jeen_gl, 1_8*4*nelec)
        else
            rc = qmckl_get_jastrow_champ_single_een_g(context, jeen_gl, 1_8*4*nelec)
        endif
        if (rc /= QMCKL_SUCCESS) call fatal_error('Error getting QMCkl e-e-n Jastrow gl.')
        do i = 1, nelec
            fjn(1,i) = fjn(1,i) +  jeen_gl(i+nelec*0)
            fjn(2,i) = fjn(2,i) +  jeen_gl(i+nelec*1)
            fjn(3,i) = fjn(3,i) +  jeen_gl(i+nelec*2)
        enddo

    endif


    end subroutine

end module
