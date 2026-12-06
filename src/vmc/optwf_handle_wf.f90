module optwf_handle_wf
      use error,   only: fatal_error
      use jastrow4_mod, only: nterms4
      interface ! LAPACK interface
        SUBROUTINE dcopy(N,DX,INCX,DY,INCY)
!*  -- Reference BLAS level1 routine --
!*  -- Reference BLAS is a software package provided by Univ. of Tennessee,    --
!*  -- Univ. of California Berkeley, Univ. of Colorado Denver and NAG Ltd..--
          INTEGER INCX,INCY,N
          DOUBLE PRECISION DX(*),DY(*)
        end subroutine
      end interface
contains
!-----------------------------------------------------------------------
      subroutine write_wf(iwf_fit,iter)

      use mpi
      use mpiconf, only: idtask
      use contrl_file, only: ounit
      use optwf_control,      only: ioptorb, ioptjas
#if defined(HDF5_FOUND)
      use vmc_store_hdf5_mod, only: vmc_store_hdf5
#endif

#if defined(TREXIO_FOUND) && defined(QMCKL_FOUND) 
      use qmckl_data
      use trexio_read_data, only: update_trexio_orbitals, jastrow_update_qmckl
      use orbitals_qmckl_mod, only: orbitals_init_qmckl
      use jastrow_qmckl_mod, only: jastrow_init_qmckl
#endif

      implicit none

      integer :: iter, iwf_fit
      character(len=80) filetype,wf,itn

#if defined(TREXIO_FOUND) && defined(QMCKL_FOUND) 
      if(ioptorb.ne.0.and.use_qmckl_orbitals) then
        call update_trexio_orbitals
        call orbitals_init_qmckl(.False.)
      endif
      if(ioptjas.ne.0.and.use_qmckl_jastrow) then
        call jastrow_update_qmckl(qmckl_no_ctx)
        call jastrow_init_qmckl(qmckl_no_ctx)
      endif
#endif

      if(iter.lt.0) then
!        wf is only filled in the else branch below; format it here too,
!        otherwise the file name is built from uninitialized memory
        write(wf,'(i1)') iwf_fit
        filetype='_optimal.'//wf(1:index(wf,' ')-1)
       else
        write(wf,'(i1)') iwf_fit
        if(iter.lt.10) then
          write(itn,'(i1)') iter
         elseif(iter.lt.100) then
          write(itn,'(i2)') iter
         elseif(iter.lt.1000) then
          write(itn,'(i3)') iter
        endif
        filetype='_optimal.'//wf(1:index(wf,' ')-1)//'.iter'//itn(1:index(itn,' ')-1)
      endif

#if defined(HDF5_FOUND)
      call vmc_store_hdf5('restart_vmc'//filetype(1:index(filetype,' ')-1)//'.hdf5')
#endif

      if(idtask.ne.0) return

      call write_lcao(iwf_fit,filetype)
      call write_jastrow(iwf_fit,filetype)
      call write_ci(iwf_fit,filetype)
      call write_bf(iwf_fit,filetype)

      return
      end
!-----------------------------------------------------------------------
      subroutine write_wf_best
      implicit none

      call restore_jastrow_best
      call restore_lcao_best
      call restore_ci_best
      call write_wf(1,-1)

      return
      end
!-----------------------------------------------------------------------
      subroutine write_jastrow(iwf_fit,filetype)

      use system, only: nctype
      use jastrow, only: nspin1, nspin2, b, c, scalek, a4, norda, nordb, nordc, ijas, isc
      use bparm, only: nspin2b
      use optwf_control, only: ioptjas
      use optwf_nparmj, only: nparma, nparmb, nparmc
      use vmc_mod, only: nwftypejas, nstoj, extraj, jtos
      use precision_kinds, only: dp
      use system,  only: nctype

      implicit none

      integer :: i, isp, ict, iwf_fit, mparmja, k
      integer :: mparmjb, mparmjc
      character(len=50) fmt, temp
      character(len=40) filename,filetype

      if(ioptjas.eq.0) return

      filename='jastrow'//filetype(1:index(filetype,' ')-1)
      open(2,file=filename,status='unknown')
      write(2,'(''jastrow_parameter'',i4)') iwf_fit
      write(2,'(3i3,a28)') norda,nordb,nordc,' norda,nordb,nordc'

      if(ijas.eq.4) then

!      tmp
         write(2,'(f13.8,a15)') scalek(1),' scalek'
         do k=1,nwftypejas
!     if (extraj.eq.1) write(2,'(''jastrows_to_states'',i6,<nstoj(k)>i4)')
!     &                          nstoj(k), (jtos(k,i),i=1,nstoj(k))             ! Intel version
            if (extraj.eq.1) write(temp,'(a,i0,a,a)') '(a,1x,i0,1x,',nstoj(k),'(1x,i0,1x)',')'
            if (extraj.eq.1) write(2,temp) "jastrows_to_states",nstoj(k),(jtos(k,i),i=1,nstoj(k)) ! GNU version

            mparmja=2+max(0,norda-1)
            mparmjb=2+max(0,nordb-1)
            mparmjc=nterms4(nordc)
            if(mparmja.gt.0) then
               write(fmt,'(''('',i2,''f13.8,a28)'')') mparmja
            else
               write(fmt,'(''(a28)'')')
            endif
            do ict=1,nctype
               write(2,fmt) (a4(i,ict,k),i=1,mparmja),' (a(iparmj),iparmj=1,nparma)'
            enddo

            if(mparmjb.gt.0) then
               write(fmt,'(''('',i2,''f13.8,a28)'')') mparmjb
            else
               write(fmt,'(''(a28)'')')
            endif
            do isp=1,nspin2b
               write(2,fmt) (b(i,isp,k),i=1,mparmjb),' (b(iparmj),iparmj=1,nparmb)'
            enddo

            if(mparmjc.gt.0) then
               write(fmt,'(''('',i2,''f13.8,a28)'')') mparmjc
            else
               write(fmt,'(''(a28)'')')
            endif
            do ict=1,nctype
               write(2,fmt) (c(i,ict,k),i=1,mparmjc),' (c(iparmj),iparmj=1,nparmc)'
            enddo
         enddo

      else

!     tmp

         do k=1,nwftypejas
!     if (extraj.eq.1) write(2,'(''jastrows_to_states'',i6,<nstoj(k)>i4)')
!     &                          nstoj(k), (jtos(k,i),i=1,nstoj(k))             ! Intel version
            if (extraj.eq.1) write(temp,'(a,i0,a,a)') '(a,1x,i0,1x,',nstoj(k),'(1x,i0,1x)',')'
            if (extraj.eq.1) write(2,temp) "jastrows_to_states",nstoj(k),(jtos(k,i),i=1,nstoj(k)) ! GNU version

            mparmja=norda
            mparmjb=nordb
            mparmjc=nterms4(nordc)
            if(mparmja.gt.0) then
               write(fmt,'(''('',i2,''f13.8,a28)'')') mparmja+1
               do ict=1,nctype
                  write(2,fmt) (a4(i,ict,k),i=1,mparmja+1),' (a(iparmj),iparmj=1,nparma)'
               enddo
            else
               write(fmt,'(''(a28)'')')
               do ict=1,nctype
                  write(2,fmt) ' (a(iparmj),iparmj=1,nparma)'
               enddo
            endif

            if(mparmjb.gt.0) then
               write(fmt,'(''('',i2,''f13.8,a28)'')') mparmjb+1
               do isp=1,nspin2b
                  write(2,fmt) (b(i,isp,k),i=1,mparmjb+1),' (b(iparmj),iparmj=1,nparmb)'
               enddo
            else
               write(fmt,'(''(a28)'')')
               do isp=1,nspin2b
                  write(2,fmt) ' (b(iparmj),iparmj=1,nparmb)'
               enddo
            endif

            if(mparmjc.gt.0) then
               write(fmt,'(''('',i2,''f13.8,a28)'')') mparmjc
            else
               write(fmt,'(''(a28)'')')
            endif
            do ict=1,nctype
               write(2,fmt) (c(i,ict,k),i=1,mparmjc),' (c(iparmj),iparmj=1,nparmc)'
            enddo
         enddo

      endif

      write(2,'(''end'')')
      close(2)
      return
      end
!-----------------------------------------------------------------------
      subroutine write_lcao(iwf_fit,filetype)

      use numbas, only: numr
      use optwf_control, only: ioptorb
      use coefs, only: nbasis
      use slater, only: norb, coef
      use orbval, only: nadorb
      use inputflags, only: scalecoef
      use vmc_mod, only: nwftypeorb, otos, nstoo, extrao
      use precision_kinds, only: dp
      use slater,  only: coef,norb
      use m_trexio_basis, only: use_trexio_basis_norm, trexio_basis_file
      implicit none

      integer :: i, iwf_fit, j, k
      character(len=40) filename,filetype, temp

      if(ioptorb.eq.0) return

      filename='orbitals'//filetype(1:index(filetype,' ')-1)
      open(2,file=filename,status='unknown')
! the coefficients refer to the AOs built from the trexio file (TREXIO convention): record its name (no path)
      if (use_trexio_basis_norm) then
        write(2,'(a,1x,a)') 'trexio_file', trim(trexio_basis_file(index(trexio_basis_file,'/',back=.true.)+1:))
      endif
      write(2,'(''lcao '',3i4)') norb+nadorb,nbasis,iwf_fit

      do k=1,nwftypeorb
!        if (extrao.eq.1) write(2,'(''orbitals_to_states'',i6,<nstoo(k)>i4)')
!     &                         nstoo(k), (otos(k,i),i=1,nstoo(k))           ! Intel version

        if (extrao.eq.1) write(temp,'(a,i0,a,a)') '(a,1x,i0,1x,',nstoo(k),'(1x,i0,1x)',')'
        if (extrao.eq.1) write(2,temp) "orbitals_to_states",nstoo(k),(otos(k,i),i=1,nstoo(k)) ! GNU version

        do i=1,norb+nadorb
          write(2,'(1000e20.8)') (coef(j,i,k)/scalecoef,j=1,nbasis)
        enddo

      enddo
      write(2,'(''end'')')
      close(2)

      return
      end
!-----------------------------------------------------------------------
      subroutine write_ci(iwf_fit,filetype)

      use csfs,    only: ccsf,cxdet,iadet,ibdet,icxdet,ncsf,nstates
      use dorb_m,  only: iworbd
      use optwf_control, only: ioptci
      use slater,  only: cdet,kref,ndet
      use system,  only: nelec,nup

      implicit none

      integer :: i, istate, iwf_fit, j
      integer :: k, nmap, nptr, nterm
      character(len=40) filename,filetype

      if(ioptci.eq.0) return

      filename='det'//filetype(1:index(filetype,' ')-1)
      open(2,file=filename,status='unknown')

      write(2,'(''&electrons nelec '',i4,'' nup '',i4)') nelec,nup
      write(2,'(''# kref'',i4)') kref
      do istate=1,nstates
      write(2,'(''# State '',i4)') istate
      write(2,'(''determinants'',i10,i4)') ndet,iwf_fit
      write(2,'(100f15.8)') (cdet(i,istate,1),i=1,ndet)
      do k=1,ndet
       write(2,'(100i4)') (iworbd(i,k),i=1,nelec)
      enddo
      enddo

      write(2,'(''end'')')

      if(ncsf.ne.0) then
        write(2,'(''csf '',i10,i4)') ncsf,nstates
        do i=1,nstates
          write(2,'(100f15.8)') (ccsf(j,i,1),j=1,ncsf)
        enddo
        write(2,'(''end'')')
!
        nmap=0
        do i=1,ncsf
          nmap=nmap+ibdet(i)-iadet(i)+1
        enddo
        write(2,'(''csfmap'')')
        write(2,'(3i10)') ncsf,ndet,nmap
        nptr=0
        do i=1,ncsf
         nterm=ibdet(i)-iadet(i)+1
         write(2,'(i10)') ibdet(i)-iadet(i)+1
         do j=1,nterm
           nptr=nptr+1
           write(2,'(i10,f10.6)') icxdet(nptr),cxdet(nptr)
         enddo
        enddo
        write(2,'(''end'')')
      endif

      close(2)

      return
      end

      subroutine write_bf(iwf_fit,filetype)


      use optwf_control, only: ioptbf
      use vmc_mod, only: nwftypeorb
      use m_backflow, only: ibackflow, nparm_bf, parm_bf, norda_bf, nordb_bf, nspin_bf_ee, nordc_bf, cutoff_scale, ncparm_bf, cutoff_b_offset, cutoff_a_offset, cutoff_c_offset, ee_coeff_offset, en_coeff_offset, een_coeff_offset, ee_coeff_block_size, en_coeff_block_size, een_component_block_size
      use system, only: nctype
      implicit none

      integer :: i, index, iwf_fit, j, k, ict, l, m, n
      integer :: ee_spin, c_offset
      character(len=40) filename,filetype, temp
      character(len=50) fmt

      if(ioptbf.eq.0) return

      filename='backflow'//filetype(1:index(filetype,' ')-1)
      open(2,file=filename,status='unknown')

      write(2,'(''backflow'',i4)') ibackflow
      write(2,'(5i5,a39)') norda_bf,nordb_bf,nordc_bf,nparm_bf,nspin_bf_ee, ' norda,nordb,nordc,nparm,nspin_bf_ee'
      write(2,'(1i3,a10)') cutoff_scale,' C'

      if (norda_bf.gt.0) then
        write(fmt,'(''('',i5,''f13.8,a10)'')') nctype
        write(2,fmt) (parm_bf(cutoff_a_offset + i - 1),i=1,nctype),' cutoff-a'
      endif
      if (nordb_bf.gt.0) then
        write(2,'(f13.8,a10)') parm_bf(cutoff_b_offset),' cutoff-b'
      endif
      if (nordc_bf.gt.0) then
        write(fmt,'(''('',i5,''f13.8,a10)'')') nctype
        write(2,fmt) (parm_bf(cutoff_c_offset + i - 1),i=1,nctype),' cutoff-c'
      endif


      if(norda_bf.gt.0) then
        write(fmt,'(''('',i2,''f13.8,a10)'')') norda_bf+1
      else
        write(fmt,'(''(a10)'')')
      endif
      do ict=1,nctype
        write(2,fmt) (parm_bf(en_coeff_offset + (ict-1)*(norda_bf+1)+i),i=1,norda_bf+1),' e-n'
      enddo 

      if(nordb_bf.gt.0) then
        write(fmt,'(''('',i2,''f13.8,a10)'')') nordb_bf+1
      else
        write(fmt,'(''(a10)'')')
      endif
      write(2,fmt) (parm_bf(ee_coeff_offset+i),i=1,nordb_bf+1),' e-e(par)'
      if (nspin_bf_ee.eq.2) then
        write(2,fmt) (parm_bf(ee_coeff_offset+ee_coeff_block_size+i),i=1,nordb_bf+1),' e-e(anti)'
      endif

      if (nordc_bf.gt.0) then
        write(fmt,'(''('',i5,''f13.8,a10)'')') ncparm_bf
      else
        write(fmt,'(''(a10)'')')
      endif
      do ee_spin = 1, nspin_bf_ee
        c_offset = een_coeff_offset + (ee_spin-1)*een_component_block_size
        do ict=1,nctype
          if (nspin_bf_ee.eq.2 .and. ee_spin.eq.1) then
            write(2,fmt) (parm_bf(c_offset + (ict-1)*ncparm_bf + i),i=1,ncparm_bf),' E-e-n(par)'
          elseif (nspin_bf_ee.eq.2 .and. ee_spin.eq.2) then
            write(2,fmt) (parm_bf(c_offset + (ict-1)*ncparm_bf + i),i=1,ncparm_bf),' E-e-n(anti)'
          else
            write(2,fmt) (parm_bf(c_offset + (ict-1)*ncparm_bf + i),i=1,ncparm_bf),' E-e-n'
          endif
        enddo
      enddo
      if (nordc_bf.gt.0) then
        write(fmt,'(''('',i5,''f13.8,a10)'')') ncparm_bf
      endif
      do ee_spin = 1, nspin_bf_ee
        c_offset = een_coeff_offset + nspin_bf_ee*een_component_block_size + (ee_spin-1)*een_component_block_size
        do ict=1,nctype
          if (nspin_bf_ee.eq.2 .and. ee_spin.eq.1) then
            write(2,fmt) (parm_bf(c_offset + (ict-1)*ncparm_bf + i),i=1,ncparm_bf),' e-e-N(par)'
          elseif (nspin_bf_ee.eq.2 .and. ee_spin.eq.2) then
            write(2,fmt) (parm_bf(c_offset + (ict-1)*ncparm_bf + i),i=1,ncparm_bf),' e-e-N(anti)'
          else
            write(2,fmt) (parm_bf(c_offset + (ict-1)*ncparm_bf + i),i=1,ncparm_bf),' e-e-N'
          endif
        enddo
      enddo

      write(2,'(''end'')')
      close(2)

      return
      end
!-----------------------------------------------------------------------
      subroutine setup_wf

      implicit none

      integer :: k

      do k=2,3
        call copy_jastrow(k,1)
        call copy_lcao(k,1)
        call copy_ci(k,1)
      enddo

      return
      end
!-----------------------------------------------------------------------
      subroutine save_wf

      use optwf_control, only: ioptci,ioptjas,ioptorb

      implicit none

      if(ioptjas.ne.0) call save_jastrow
      if(ioptorb.ne.0) call save_lcao
      if(ioptci.ne.0) call save_ci

      return
      end
!-----------------------------------------------------------------------
      subroutine restore_wf(ito,ifrom)

      use optwf_control, only: ioptci,ioptjas,ioptorb

      implicit none

      integer :: ifrom, ito

      if(ioptjas.ne.0) call restore_jastrow(ito,ifrom)
      if(ioptorb.ne.0) call restore_lcao(ito,ifrom)
      if(ioptci.ne.0) call restore_ci(ito)

      return
      end
!-----------------------------------------------------------------------
      subroutine save_wf_best(ioptjas,ioptorb,ioptci)

      implicit none

      integer :: ioptci, ioptjas, ioptorb

      if(ioptjas.ne.0) call save_jastrow_best
      if(ioptorb.ne.0) call save_lcao_best
      if(ioptci.ne.0) call save_ci_best

      return
      end
!-----------------------------------------------------------------------
      subroutine save_jastrow

      use bparm,   only: nspin2b
      use jastrow, only: ijas, norda,nordb,nordc
      use jastrow, only: a4,b,c,nordj1
      use save_mod,only: mparmja, mparmjb, mparmjc
      use save_mod,only: a4_save, b_save, c_save
      use multiple_geo, only: MWF, nwftype
      use precision_kinds, only: dp
      use system, only: nctype, nctype_tot
      use jastrow, only: b, c, a4, norda, nordb, nordc, nordj1
      use bparm, only: nspin2b
      use vmc_mod, only: nwftypejas
      use optwf_control, only: method

      implicit none

      integer :: i, isp, iadiag, ict, k

! Save parameters corresponding to run generating hessian

      if(ijas.eq.1) then
         mparmja=norda
         mparmjb=nordb
      else
         mparmja=2+max(0,norda-1)
         mparmjb=2+max(0,nordb-1)
      endif

      mparmjc=nterms4(nordc)

      if (method.eq.'sr_n'.and.nwftypejas.gt.1) then
        if(.not.allocated(a4_save)) allocate(a4_save(nordj1,nctype_tot,nwftypejas))
        if(.not.allocated(b_save)) allocate(b_save(nordj1,2,nwftypejas))
        if(.not.allocated(c_save)) allocate(c_save(83,nctype_tot,nwftypejas))
        do k=1,nwftypejas
          do ict=1,nctype
            do i=1,mparmja
              a4_save(i,ict,k)=a4(i,ict,k)
            enddo
          enddo
          do isp=1,nspin2b
            do i=1,mparmjb
              b_save(i,isp,k)=b(i,isp,k)
            enddo
          enddo
          do ict=1,nctype
            do i=1,mparmjc
              c_save(i,ict,k)=c(i,ict,k)
            enddo
          enddo
        enddo

      else
        if(.not.allocated(a4_save)) allocate(a4_save(nordj1,nctype_tot,nwftype))
        if(.not.allocated(b_save)) allocate(b_save(nordj1,2,nwftype))
        if(.not.allocated(c_save)) allocate(c_save(83,nctype_tot,nwftype))

        do ict=1,nctype
          do i=1,mparmja
            a4_save(i,ict,1)=a4(i,ict,1)
          enddo
        enddo
        do isp=1,nspin2b
          do i=1,mparmjb
            b_save(i,isp,1)=b(i,isp,1)
          enddo
        enddo
        do ict=1,nctype
          do i=1,mparmjc
            c_save(i,ict,1)=c(i,ict,1)
          enddo
        enddo

      endif
      end subroutine
!-----------------------------------------------------------------------
      subroutine restore_jastrow(ito,ifrom)
      use bparm, only: nspin2b
      use jastrow, only: b, c, a4, norda, nordb, nordc, nordj1
      use scale_dist_mod, only: set_scale_dist
      use save_mod,only: mparmja, mparmjb, mparmjc
      use save_mod,only: a4_save, b_save, c_save
      use system, only: nctype

      implicit none

      integer :: i, isp, ito, ifrom, ict

      do ict=1,nctype
        do i=1,mparmja
          a4(i,ict,ito)=a4_save(i,ict,ifrom)
        enddo
      enddo
      do isp=1,nspin2b
        do i=1,mparmjb
          b(i,isp,ito)=b_save(i,isp,ifrom)
        enddo
      enddo
      do ict=1,nctype
        do i=1,mparmjc
          c(i,ict,ito)=c_save(i,ict,ifrom)
        enddo
      enddo

      call set_scale_dist(ito,0)

      return
      end
!-----------------------------------------------------------------------
      subroutine save_lcao

      use coefs,   only: nbasis
      use multiple_geo, only: nwftype
      use optwf_control, only: method
      use precision_kinds, only: dp
      use vmc_mod, only: norb_tot, nwftypeorb
      use save_mod, only: coef_save
      use slater, only: norb, coef

      implicit none

      integer :: i, iadiag, j, k

      if (method.eq.'sr_n'.and.nwftypeorb.gt.1) then
        if (.not. allocated(coef_save)) allocate(coef_save(nbasis, norb_tot, nwftypeorb))

        do k=1,nwftypeorb
          do i=1,norb
            do j=1,nbasis
              coef_save(j,i,k)=coef(j,i,k)
            enddo
          enddo
        enddo

      else
        if (.not. allocated(coef_save)) allocate(coef_save(nbasis, norb_tot, nwftype))

        do i=1,norb
          do j=1,nbasis
            coef_save(j,i,1)=coef(j,i,1)
          enddo
        enddo

      endif

      end subroutine
!-----------------------------------------------------------------------
      subroutine restore_lcao(ito,ifrom)
      use coefs, only: nbasis
      use save_mod, only: coef_save
      use slater, only: norb, coef
      implicit none
      integer :: i, ifrom, ito, j

      do i=1,norb
        do j=1,nbasis
          coef(j,i,ito)=coef_save(j,i,ifrom)
        enddo
      enddo

      return
      end
!-----------------------------------------------------------------------
      subroutine save_ci

      use csfs,    only: ccsf,cxdet,iadet,ibdet,icxdet,ncsf,nstates
      use mstates_mod, only: MSTATES
      use precision_kinds, only: dp
      use save_mod, only: cdet_save, ccsf_save
      use set_input_data, only: multideterminants_define
      use slater,  only: cdet,ndet

      implicit none

      integer :: i, iadiag, icsf, j, k

      if(.not. allocated(cdet_save)) allocate(cdet_save(ndet,MSTATES))
      if(.not. allocated(ccsf_save)) allocate(ccsf_save(ndet,MSTATES))

      do j=1,nstates
        do i=1,ndet
          cdet_save(i,j)=cdet(i,j,1)
        enddo
      enddo

      do j=1,nstates
       do icsf=1,ncsf
        ccsf_save(icsf,j)=ccsf(icsf,j,1)
       enddo
      enddo

      end subroutine
!-----------------------------------------------------------------------
      subroutine restore_ci(ito)
      use csfs,    only: ccsf,cxdet,iadet,ibdet,icxdet,ncsf,nstates
      use mstates_mod, only: MSTATES
      use save_mod, only: cdet_save, ccsf_save
      use set_input_data, only: multideterminants_define
      use slater,  only: cdet,ndet
      implicit none
      integer :: i, icsf, ito, j, k
      integer :: kx

      if(.not. allocated(cdet_save)) allocate(cdet_save(ndet,MSTATES))
      if(.not. allocated(ccsf_save)) allocate(ccsf_save(ndet,MSTATES))

      do j=1,nstates
        do i=1,ndet
          cdet(i,j,ito)=cdet_save(i,j)
        enddo
      enddo

      do j=1,nstates
       do icsf=1,ncsf
        ccsf(icsf,j,ito)=ccsf_save(icsf,j)
       enddo
      enddo

! if kref (iwdorb, cxdet) has changed
      if(ncsf.gt.0) then
        do j=1,nstates
          do k=1,ndet
            cdet(k,j,ito)=0
          enddo
          do icsf=1,ncsf
            do k=iadet(icsf),ibdet(icsf)
              kx=icxdet(k)
              cdet(kx,j,ito)=cdet(kx,j,ito)+ccsf(icsf,j,ito)*cxdet(k)
            enddo
          enddo
        enddo

      endif

! reset kref=1
      call multideterminants_define(0)

      return
      end
!-----------------------------------------------------------------------
      subroutine copy_jastrow(ito,ifrom)

      use bparm, only: nspin2b
      use jastrow, only: b, c, scalek, a4, ijas, norda, nordb, nordc
      use scale_dist_mod, only: set_scale_dist
      use system, only: nctype

      implicit none

      integer :: i, isp, ito, ifrom, ict, mparmja, mparmjb, mparmjc

      if(ijas.eq.1) then
        mparmja=norda
        mparmjb=nordb

        do ict=1,nctype
          a4(mparmja+1,ict,ito)=a4(mparmja+1,ict,ifrom)
        enddo
        do isp=1,nspin2b
          b(mparmjb+1,isp,ito)=b(mparmjb+1,isp,ifrom)
        enddo
      else
        mparmja=2+max(0,norda-1)
        mparmjb=2+max(0,nordb-1)
        scalek(ito)=scalek(ifrom)
      endif

      mparmjc=nterms4(nordc)

      do ict=1,nctype
        do i=1,mparmja
          a4(i,ict,ito)=a4(i,ict,ifrom)
        enddo
      enddo
      do isp=1,nspin2b
        do i=1,mparmjb
          b(i,isp,ito)=b(i,isp,ifrom)
        enddo
      enddo
      do ict=1,nctype
        do i=1,mparmjc
          c(i,ict,ito)=c(i,ict,ifrom)
        enddo
      enddo

      call set_scale_dist(ito,0)

      return
      end

!-----------------------------------------------------------------------
      subroutine copy_lcao(ito,ifrom)

      use coefs, only: nbasis
      use slater, only: norb, coef
      use orbval, only: nadorb

      implicit none

      integer :: i, ito, ifrom, j

      do i=1,norb+nadorb
        do j=1,nbasis
          coef(j,i,ito)=coef(j,i,ifrom)
        enddo
      enddo

      return
      end
!-----------------------------------------------------------------------
      subroutine copy_ci(ito,ifrom)

      use csfs,    only: ccsf,ncsf,nstates
      use slater,  only: cdet,ndet

      implicit none

      integer :: i, iadiag, icsf, ito, ifrom, j

      do j=1,nstates
        do i=1,ndet
          cdet(i,j,ito)=cdet(i,j,ifrom)
        enddo
      enddo

      do j=1,nstates
       do icsf=1,ncsf
        ccsf(icsf,j,ito)=ccsf(icsf,j,ifrom)
       enddo
      enddo

      return
      end
!-----------------------------------------------------------------------
      subroutine copy_bas_num(ito)

      use system,  only: nctype,newghostype
      use numbas,  only: rwf, d2rwf,nr,nrbas
      use numexp,  only: ae,ce

      implicit none

      integer :: i, iadiag, ito, ifrom, ic, irb

      do ic=1,nctype+newghostype
        do irb=1,nrbas(ic)
          rwf(1:nr(ic),irb,ic,ito)=rwf(1:nr(ic),irb,ic,1)
          d2rwf(1:nr(ic),irb,ic,ito)=d2rwf(1:nr(ic),irb,ic,1)
          ce(1:5,irb,ic,ito)=ce(1:5,irb,ic,1)
          ae(1:2,irb,ic,ito)=ae(1:2,irb,ic,1)
        enddo
      enddo
          
      return
      end
!-----------------------------------------------------------------------
      subroutine copy_zex(ito)

      use basis,   only: zex
      use coefs,   only: nbasis

      implicit none

      integer :: i, ito, ifrom

      do i=1,nbasis
        zex(i,ito)=zex(i,1)
      enddo

      return
      end
!-----------------------------------------------------------------------
      subroutine save_jastrow_best

      use bparm,   only: nspin2b
      use jastrow, only: ijas, norda,nordb,nordc
      use jastrow, only: a4,b,c,nordj1
      use multiple_geo, only: nwftype
      use optwf_control, only: method
      use precision_kinds, only: dp
      use save_mod, only: a4_best, b_best, c_best
      use save_mod, only:  mparmja_best, mparmjb_best, mparmjc_best
      use system,  only: nctype,nctype_tot
      use vmc_mod, only: nwftypejas

      implicit none

      integer :: i, isp, ict, k

! Save parameters corresponding to run generating hessian

      if(ijas.eq.1) then
         mparmja_best=norda
         mparmjb_best=nordb
      else
         mparmja_best=2+max(0,norda-1)
         mparmjb_best=2+max(0,nordb-1)
      endif

      mparmjc_best=nterms4(nordc)

      if (method.eq.'sr_n'.and.nwftypejas.gt.1) then
        if(.not.allocated(a4_best)) allocate(a4_best(nordj1,nctype_tot,nwftypejas))
        if(.not.allocated(b_best)) allocate(b_best(nordj1,2,nwftypejas))
        if(.not.allocated(c_best)) allocate(c_best(83,nctype_tot,nwftypejas))
        do k=1,nwftypejas

          do ict=1,nctype
            do i=1,mparmja_best
              a4_best(i,ict,k)=a4(i,ict,k)
            enddo
          enddo
          do isp=1,nspin2b
            do i=1,mparmjb_best
              b_best(i,isp,k)=b(i,isp,k)
            enddo
          enddo
          do ict=1,nctype
            do i=1,mparmjc_best
              c_best(i,ict,k)=c(i,ict,k)
            enddo
          enddo
       enddo
      else
       if(.not.allocated(a4_best)) allocate(a4_best(nordj1,nctype_tot,nwftype))
       if(.not.allocated(b_best))  allocate(b_best(nordj1,2,nwftype))
       if(.not.allocated(c_best))  allocate(c_best(83,nctype_tot,nwftype))

       do ict=1,nctype
         do i=1,mparmja_best
           a4_best(i,ict,1)=a4(i,ict,1)
         enddo
       enddo
       do isp=1,nspin2b
         do i=1,mparmjb_best
           b_best(i,isp,1)=b(i,isp,1)
         enddo
       enddo
       do ict=1,nctype
         do i=1,mparmjc_best
           c_best(i,ict,1)=c(i,ict,1)
         enddo
       enddo

      endif
   
      return
      end subroutine
!-----------------------------------------------------------------------
      subroutine restore_jastrow_best

      use bparm,   only: nspin2b
      use jastrow, only: a4,b,c,nordj1
      use multiple_geo, only: nwftype
      use optwf_control, only: method
      use scale_dist_mod, only: set_scale_dist
      use save_mod, only: a4_best, b_best, c_best
      use save_mod, only:  mparmja_best, mparmjb_best, mparmjc_best
      use system,  only: nctype,nctype_tot
      use vmc_mod, only: nwftypejas

      implicit none

      integer :: i, isp, ict, k

! Restore parameters corresponding to run generating hessian
      if (method.eq.'sr_n'.and.nwftypejas.gt.1) then
        if(.not.allocated(a4_best)) allocate(a4_best(nordj1,nctype_tot,nwftypejas))
        if(.not.allocated(b_best)) allocate(b_best(nordj1,2,nwftypejas))
        if(.not.allocated(c_best)) allocate(c_best(83,nctype_tot,nwftypejas))
        do k=1,nwftypejas
          do ict=1,nctype
            do i=1,mparmja_best
              a4(i,ict,k)=a4_best(i,ict,k)
            enddo
          enddo
          do isp=1,nspin2b
            do i=1,mparmjb_best
              b(i,isp,k)=b_best(i,isp,k)
            enddo
          enddo
          do ict=1,nctype
            do i=1,mparmjc_best
              c(i,ict,k)=c_best(i,ict,k)
            enddo
          enddo

          call set_scale_dist(k,0)
        enddo

       else
        if(.not.allocated(a4_best)) allocate(a4_best(nordj1,nctype_tot,nwftype))
        if(.not.allocated(b_best))  allocate(b_best(nordj1,2,nwftype))
        if(.not.allocated(c_best))  allocate(c_best(83,nctype_tot,nwftype))

        do ict=1,nctype
          do i=1,mparmja_best
            a4(i,ict,1)=a4_best(i,ict,1)
          enddo
        enddo
        do isp=1,nspin2b
          do i=1,mparmjb_best
            b(i,isp,1)=b_best(i,isp,1)
          enddo
        enddo
        do ict=1,nctype
          do i=1,mparmjc_best
            c(i,ict,1)=c_best(i,ict,1)
          enddo
        enddo

        call set_scale_dist(1,0)

      endif

      return
      end
!-----------------------------------------------------------------------
      subroutine save_lcao_best

      use coefs,   only: nbasis
      use multiple_geo, only: nwftype
      use optwf_control, only: method
      use precision_kinds, only: dp
      use save_mod, only: coef_best
      use slater, only: norb, coef
      use vmc_mod, only: norb_tot, nwftypeorb

      implicit none

      integer :: i, j, k

      if (method.eq.'sr_n'.and.nwftypeorb.gt.1) then
        if (.not. allocated(coef_best)) allocate(coef_best(nbasis, norb_tot, nwftypeorb))
        do k=1,nwftypeorb
          do i=1,norb
            do j=1,nbasis
              coef_best(j,i,k)=coef(j,i,k)
            enddo
          enddo
        enddo

      else

        if (.not. allocated(coef_best)) allocate(coef_best(nbasis, norb_tot, nwftype))
        do i=1,norb
          do j=1,nbasis
            coef_best(j,i,1)=coef(j,i,1)
          enddo
        enddo

      endif

      end subroutine
!-----------------------------------------------------------------------
      subroutine restore_lcao_best

      use coefs, only: nbasis
      use multiple_geo, only: nwftype
      use optwf_control, only: method
      use save_mod, only: coef_best
      use slater, only: norb, coef
      use vmc_mod, only: norb_tot, nwftypeorb
      implicit none

      integer :: i, j, k

!     if(ioptorb.eq.0) return

      if (method.eq.'sr_n'.and.nwftypeorb.gt.1) then

        if (.not. allocated(coef_best)) allocate(coef_best(nbasis, norb_tot, nwftypeorb))
        do k=1, nwftypeorb
          do i=1,norb
            do j=1,nbasis
              coef(j,i,k)=coef_best(j,i,k)
            enddo
          enddo
        enddo

      else

        if (.not. allocated(coef_best)) allocate(coef_best(nbasis, norb_tot, nwftype))
        do i=1,norb
          do j=1,nbasis
            coef(j,i,1)=coef_best(j,i,1)
          enddo
        enddo

      endif

      return
      end
!-----------------------------------------------------------------------
      subroutine save_ci_best

      use csfs,    only: ccsf,cxdet,iadet,ibdet,icxdet,ncsf,nstates
      use mstates_mod, only: MSTATES
      use precision_kinds, only: dp
      use save_mod, only: cdet_best, ccsf_best
      use set_input_data, only: multideterminants_define
      use slater,  only: cdet,ndet

      implicit none

      integer :: i, icsf, j

      if(.not. allocated(cdet_best)) allocate(cdet_best(ndet,nstates))
      if(.not. allocated(ccsf_best)) allocate(ccsf_best(ndet,nstates))

      do j=1,nstates
        do i=1,ndet
          cdet_best(i,j)=cdet(i,j,1)
        enddo
      enddo

      do j=1,nstates
       do icsf=1,ncsf
        ccsf_best(icsf,j)=ccsf(icsf,j,1)
       enddo
      enddo

      end subroutine
!-----------------------------------------------------------------------
      subroutine restore_ci_best
      use csfs,    only: ccsf,cxdet,iadet,ibdet,icxdet,ncsf,nstates
      use mstates_mod, only: MSTATES
      use save_mod, only: cdet_best, ccsf_best
      use set_input_data, only: multideterminants_define
      use slater,  only: cdet,ndet
      implicit none

      integer :: i, icsf, j, k, kx

      if(.not. allocated(cdet_best)) allocate(cdet_best(ndet,nstates))
      if(.not. allocated(ccsf_best)) allocate(ccsf_best(ndet,nstates))

!     if(ioptci.eq.0) return

      do j=1,nstates
        do i=1,ndet
          cdet(i,j,1)=cdet_best(i,j)
        enddo
      enddo

      do j=1,nstates
       do icsf=1,ncsf
        ccsf(icsf,j,1)=ccsf_best(icsf,j)
       enddo
      enddo

! if kref (iwdetorb, cxdet) has changed
      if(ncsf.gt.0) then
        do j=1,nstates
          do k=1,ndet
            cdet(k,j,1)=0
          enddo
          do icsf=1,ncsf
            do k=iadet(icsf),ibdet(icsf)
              kx=icxdet(k)
              cdet(kx,j,1)=cdet(kx,j,1)+ccsf(icsf,j,1)*cxdet(k)
            enddo
          enddo
        enddo

! reset kref=1
      call multideterminants_define(0)
      endif

      return
      end
!-----------------------------------------------------------------------
      subroutine compute_parameters(dparm,iflag,iadiag)

      use precision_kinds, only: dp
      use contrl_file, only: ounit

      implicit none

      integer :: iadiag, iflag
      real(dp), dimension(*) :: dparm

      iflag=0
      call compute_jastrow(dparm,iflag,iadiag)

      if(iflag.ne.0) return

      call compute_lcao(dparm,iadiag)
      call compute_ci(dparm,iadiag)
      call compute_bf(dparm,iadiag)

      return
      end
!-----------------------------------------------------------------------
      subroutine compute_jastrow(dparm,iflag,iadiag)

      use control, only: ipr
      use cuspinit4_mod, only: cuspinit4
      use cuspexact4_mod, only: cuspexact4
      use jastrow, only: b, c, a4
      use bparm, only: nspin2b
      use optwf_control, only: ioptjas, method
      use optwf_nparmj, only: nparma, nparmb, nparmc
      use optwf_wjas, only: iwjasa, iwjasb, iwjasc
      use precision_kinds, only: dp
      use scale_dist_mod, only: set_scale_dist
      use sr_mat_n, only: sr_state
      use system, only: nctype
      use vmc_mod, only: nwftypejas, stoj
      use contrl_file, only: ounit

      implicit none

      integer :: i, iadiag, isp, ict, iflag, iparm, j
      real(dp), dimension(*) :: dparm

      if(ioptjas.eq.0) return

! Set up cusp conditions
      call cuspinit4(0)

      j=iadiag
      if (method.eq.'sr_n'.and.nwftypejas.gt.1) j=stoj(sr_state)

! Add change to old parameters
      iparm=0
      do ict=1,nctype
        do i=1,nparma(ict)
          iparm=iparm+1
          a4(iwjasa(i,ict),ict,j)=a4(iwjasa(i,ict),ict,j)-dparm(iparm)
        enddo
      enddo
      do isp=1,nspin2b
        do i=1,nparmb(1)
          iparm=iparm+1
          b(iwjasb(i,isp),isp,j)=b(iwjasb(i,isp),isp,j)-dparm(iparm)
        enddo
      enddo
      do ict=1,nctype
        do i=1,nparmc(ict)
          iparm=iparm+1
          c(iwjasc(i,ict),ict,j)=c(iwjasc(i,ict),ict,j)-dparm(iparm)
        enddo
      enddo

      call cuspexact4(0,j)

! Check parameters a2 and b2 > -scalek
      call check_parms_jas(j,iflag)

      call set_scale_dist(j,ipr)

      return
      end
!-----------------------------------------------------------------------
      subroutine compute_lcao(dparm,iadiag)

      use vmc_mod, only: norb_tot, nwftypeorb, stoo
      use optwf_control, only: ioptorb, method, orbitals_ortho
      use optwf_parms, only: nparmd, nparmj
      use orbval, only: nadorb
      use coefs, only: nbasis
      use slater, only: norb, coef
      use optorb_cblock, only: norbterm
      use optwf_control, only: ioptorb
      use optwf_parms, only: nparmd,nparmj
      use orb_mat_022, only: ideriv
      use precision_kinds, only: dp
      use sr_mat_n, only: sr_state
      use contrl_file, only: ounit

      implicit none

      integer :: i, iadiag, io, j, jo, k, o
      real(dp), dimension(nbasis, norb_tot) :: acoef
      real(dp), dimension(*) :: dparm
      real(dp), dimension(norb+nadorb,norb+nadorb) :: xmat, umat

      if(ioptorb.eq.0) return

      if (method.eq.'sr_n'.and.nwftypeorb.gt.1) then
        o=stoo(sr_state)
       else
        o=iadiag
      endif

      if(.not.orbitals_ortho) then

        do i=1,norb
          do j=1,nbasis
            acoef(j,i)=coef(j,i,o)
          enddo
        enddo

! Update the orbitals
        do i=1,norbterm
          io=ideriv(1,i)
          jo=ideriv(2,i)
          do j=1,nbasis
            acoef(j,io)=acoef(j,io)-dparm(i+nparmj+nparmd)*coef(j,jo,o)
          enddo
        enddo

        do i=1,norb
          do j=1,nbasis
            coef(j,i,o)=acoef(j,i)
          enddo
        enddo

      else

        xmat(:,:)=0.d0
        do i=1,norbterm
          io=ideriv(1,i)
          jo=ideriv(2,i)
          xmat(io,jo)=-dparm(i+nparmj+nparmd)
        enddo

        do i=1,norb+nadorb
          do j=1,i-1
            if(xmat(i,j).ne.0.d0.and.xmat(j,i).ne.0.d0) then
              xmat(i,j)=0.5*(xmat(i,j)-xmat(j,i))
              xmat(j,i)=-xmat(i,j)
             elseif(xmat(i,j).ne.0.d0) then
              xmat(j,i)=-xmat(i,j)
             else
              xmat(i,j)=-xmat(j,i)
            endif
          enddo
        enddo

        call ortho_orbitals(norb+nadorb,xmat,umat)

        acoef(:,:)=0.d0
        do i=1,norb+nadorb
          do j=1,norb+nadorb
            do k=1,nbasis
              acoef(k,i)=acoef(k,i)+umat(i,j)*coef(k,j,o)
            enddo
          enddo
        enddo

        do i=1,norb+nadorb
          if(acoef(1,i)*coef(1,i,o).lt.0.d0) call fatal_error('COMPUTE_LCAO: orbitals have changed sign through ortho')
        enddo

        do i=1,norb+nadorb
          do j=1,nbasis
            coef(j,i,o)=acoef(j,i)
          enddo
        enddo

      endif

      return
      end
!-----------------------------------------------------------------------
      subroutine compute_ci(dparm,iadiag)

      use csfs,    only: ccsf,cxdet,iadet,ibdet,icxdet,maxcsf,ncsf,nstates
      use optwf_control, only: ioptci,ioptjas,ioptorb,method
      use optwf_parms, only: nparmj
      use precision_kinds, only: dp
      use slater,  only: cdet,ndet
      use sr_mat_n, only: sr_state

      implicit none

      integer :: i, iadiag, icsf, idet, ish, j
      integer :: jx, k
      real(dp) :: c90
      real(dp), dimension(*) :: dparm

      if(ioptci.eq.0) return

! Update the ci coef
      if((method.eq.'linear'.or.method.eq.'lin_d').and.ioptjas+ioptorb.eq.0) then
        do k=1,nstates

          if(ncsf.eq.0) then
            do idet=1,ndet
              cdet(idet,k,1)=dparm(idet+ndet*(k-1))
            enddo
           else
            do j=1,ndet
              cdet(j,k,1)=0.0d0
            enddo
            do icsf=1,ncsf
              do j=iadet(icsf),ibdet(icsf)
                jx=icxdet(j)
                cdet(jx,k,1)=cdet(jx,k,1)+dparm(icsf+ncsf*(k-1))*cxdet(j)
              enddo
              ccsf(icsf,k,1)=dparm(icsf+ncsf*(k-1))
            enddo
          endif

        enddo
      else
        if(ncsf.eq.0) then
          do idet=2,ndet
            cdet(idet,sr_state,iadiag)=cdet(idet,sr_state,iadiag)-dparm(idet-1+nparmj)
          enddo
        else
          do icsf=1,maxcsf(sr_state)-1
            do j=iadet(icsf),ibdet(icsf)
              jx=icxdet(j)
              cdet(jx,sr_state,iadiag)=cdet(jx,sr_state,iadiag)-dparm(icsf+nparmj)*cxdet(j)
            enddo
            ccsf(icsf,sr_state,iadiag)=ccsf(icsf,sr_state,iadiag)-dparm(icsf+nparmj)
          enddo

          ish=1
          do icsf=maxcsf(sr_state)+1,ncsf
            do j=iadet(icsf),ibdet(icsf)
              jx=icxdet(j)
              cdet(jx,sr_state,iadiag)=cdet(jx,sr_state,iadiag)-dparm(icsf-ish+nparmj)*cxdet(j)
            enddo
            ccsf(icsf,sr_state,iadiag)=ccsf(icsf,sr_state,iadiag)-dparm(icsf-ish+nparmj)
          enddo

        endif
      endif

!     do 90 j=1,nstates
!90     write(ounit,'(''csf ='',1000f20.15)') (ccsf(i,j,iadiag),i=1,ncsf)

      return
      end


      subroutine compute_bf(dparm,iadiag)
        use m_backflow, only: ibackflow, nparm_bf, parm_bf, cutoff_count
        use backflow_mod, only: fix_cusp, init_cusp
        use optwf_control, only: ioptbf, ibf_opt_cutoff
        use precision_kinds, only: dp
        use optorb_cblock, only: norbterm
         use optwf_parms, only: nparmj, nparmd
        implicit none
        integer :: i, iadiag, bf_first
        real(dp), dimension(*) :: dparm

        if(ioptbf.eq.0) return

        bf_first = 1
        if (.not. ibf_opt_cutoff) bf_first = cutoff_count + 1
        do i=bf_first,nparm_bf
          parm_bf(i)=parm_bf(i)-dparm(i-bf_first+1+nparmj+nparmd+norbterm)
        enddo

        ! Rebuild cusp constraint matrix since cutoff may have changed
        call init_cusp()
        call fix_cusp()
        return
      end

!-----------------------------------------------------------------------
      subroutine check_parms_jas(k,iflag)

      use system, only: nctype
      use jastrow, only: ijas, b, scalek, a4
      use bparm, only: nspin2b
      use optwf_nparmj, only: nparma, nparmb
      use optwf_wjas, only: iwjasa, iwjasb
      use optwf_control, only: method
      use precision_kinds, only: dp
      use contrl_file,    only: ounit
      use vmc_mod, only: nwftypejas

      implicit none

      integer :: i, isp, ict, iflag, iflaga, iflagb, k
      real(dp) :: scalem

      if(ijas.eq.1) return
      iflag=0
      iflaga=0
      iflagb=0

      scalem=-scalek(1)

      do ict=1,nctype
        do i=1,nparma(ict)
          if(iwjasa(i,ict).eq.2.and.a4(2,ict,k).le.scalem) iflaga=1
        enddo
      enddo

      if(iflaga.eq.1) then
        do ict=1,nctype
          write(ounit,*) "Jastrow type: ", k
          write(ounit,'(''a2 < -scalek'',f10.5)') a4(2,ict,k)
        enddo
      endif
      do isp=1,nspin2b
        do i=1,nparmb(1)
          if(iwjasb(i,isp).eq.2.and.b(2,isp,k).le.scalem) iflagb=1
        enddo
      enddo
      if(iflagb.eq.1) then
        write(ounit,*) "Jastrow type: ", k
        write(ounit,'(''b2 < -scalek'',f10.5)') b(2,1,k)
      endif

      if(iflaga.eq.1.or.iflagb.eq.1) iflag=1

      return
      end

!-----------------------------------------------------------------------
      subroutine test_solution_parm(nparm,dparm, &
                    dparm_norm,dparm_norm_min,add_diag,iflag)
      use contrl_file, only: ounit
      use precision_kinds, only: dp

      implicit none

      integer :: i, iflag, nparm
      real(dp) :: add_diag, dparm_norm, dparm_norm_min
      real(dp), dimension(*) :: dparm

      iflag=0
      if(add_diag.le.0.d0) return

! Calculate rms change in parameters
      dparm_norm=0.0d0
      do i=1,nparm
        dparm_norm=dparm_norm+dparm(i)**2
      enddo
      dparm_norm=sqrt(dparm_norm/nparm)

      write(ounit,'(''dparm_norm,adiag ='',3g12.5)') &
      dparm_norm,add_diag

      if(dparm_norm.gt.dparm_norm_min) iflag=1

      return
      end
!-----------------------------------------------------------------------
      subroutine save_nparms

      use optwf_control, only: ioptci, ioptjas, ioptorb
      use optwf_parms, only: nparmd, nparmj
      use optorb_cblock, only: norbterm, nreduced
      use ci000, only: nciterm
      use contrl_file,    only: ounit
      use orbval, only: nadorb
      use save_mod, only: nciterm_sav, norbterm_sav, nparmd_sav, nparmj_sav, nreduced_sav, nadorb_sav

      implicit none

      nparmj_sav=nparmj
      norbterm_sav=norbterm
      nreduced_sav=nreduced
      nciterm_sav=nciterm
      nparmd=max(nciterm-1,0)
      nparmd_sav=nparmd
      nadorb_sav=nadorb

      write(ounit,'(''Saved max number of parameters, nparmj,norb,nciterm,nciterm-1: '',5i5)') nparmj,norbterm,nciterm,nparmd
      end subroutine
!-----------------------------------------------------------------------
      subroutine set_nparms

      use ci000, only: nciterm
      use contrl_file,    only: ounit
      use optorb_cblock, only: norbterm, nreduced
      use optwf_control, only: ioptci, ioptjas, ioptorb
      use optwf_parms, only: nparmd, nparmj
      use orbval, only: nadorb
      use save_mod, only: nciterm_sav, norbterm_sav, nparmd_sav, nparmj_sav, nreduced_sav, nadorb_sav
      implicit none

      nparmj=nparmj_sav
      nparmd=nparmd_sav
      norbterm=norbterm_sav
      nreduced=nreduced_sav
      nciterm=nciterm_sav
      nadorb=nadorb_sav

      if(ioptjas.eq.0) nparmj=0
      if(ioptorb.eq.0) then
        norbterm=0
        nreduced=0
        nadorb=0
      endif
      if(ioptci.eq.0) then
        nciterm=0
        nparmd=0
      endif

      write(ounit,'(''Max number of parameters set to nparmj,norb,nciterm,nciterm-1: '',5i5)') nparmj,norbterm,nciterm,nparmd
      call set_nparms_tot

      return
      end
!-----------------------------------------------------------------------
      subroutine set_nparms_tot

      use optwf_control, only: ioptci, ioptjas, ioptorb, ioptbf, nparm
      use optwf_parms, only: nparmd, nparmj
      use optorb_cblock, only: norbterm
      use ci000, only: nciterm
      use optwf_control, only: method
      use contrl_file,    only: ounit
      use m_backflow, only: nparm_bf_opt
      implicit none

      integer :: i0

! Note: we do not vary the first (i0) CI coefficient unless a run where we only optimize the CI coefs

      if(method.eq.'sr_n') then

        nparmd=max(nciterm-1,0)
        nparm=nparmj+nparmd+norbterm+nparm_bf_opt

      elseif(method.eq.'linear'.or.method.eq.'lin_d' .or. method.eq.'mix_n') then

       i0=0
       if(ioptci.ne.0) i0=1
       if(ioptjas.eq.0.and.ioptorb.eq.0) i0=0

       nparmd=max(nciterm-1,0)
       nparm=nparmj+norbterm+nciterm-i0

      elseif(method.eq.'mix_n') then

       nparm=nparmj+norbterm+nciterm

      endif

      write(ounit,'(/,1x,a)')            'Number of parameters'
      write(ounit,'(1x,a)')              '------------------------------'
      write(ounit,'(3x,a,t18,a,i11)')    'Jastrow',  ':', nparmj
      write(ounit,'(3x,a,t18,a,i11)')    'CI',       ':', nciterm
      write(ounit,'(3x,a,t18,a,i11)')    'Orbitals', ':', norbterm
      write(ounit,'(3x,a,t18,a,i11)')    'Backflow', ':', nparm_bf_opt
      write(ounit,'(1x,a)')              '------------------------------'
      write(ounit,'(3x,a,t18,a,i11)')    'Total',    ':', nparm
      write(ounit,'(1x,a)')              '------------------------------'

      return
      end
!-----------------------------------------------------------------------
      subroutine optwf_store(l,wt,wt_sqrt,psid,energy)
! store elocal and derivatives of psi for each configuration (call in vmc)

      use sr_mod, only: mparm, mconf
      use optwf_parms, only: nparmj
      use csfs, only: maxcsf,nstates
      use derivjas, only: gvalue
      use optwf_control, only: ioptci, ioptjas, ioptorb, ioptbf, ibf_opt_cutoff
      use optwf_func, only: ifunc_omega
      use optwf_parms, only: nparmj
      use sr_mat_n, only: elocal, nconf_n, sr_ho, ortho
      use sr_mat_n, only: sr_o, wtg
      use deloc_dj_m, only: denergy
      use m_force_analytic, only: iforce_analy
      use optorb_cblock, only: norbterm
      use orb_mat_001, only: orb_ho, orb_o
      use ci000, only: nciterm
      use ci001_blk, only: ci_o
      use ci003_blk, only: ci_e
      use optwf_control, only: method
      use sr_mod, only: izvzb, i_sr_rescale
      use precision_kinds, only: dp
      use optgeo_lib, only: force_store
      use vmc_mod, only: nwftypeorb, nwftypejas, stoj, stoo
      use contrl_file, only: ounit
      use control_vmc, only: vmc_nstep, vmc_nblk_max
      use m_backflow, only: nparm_bf_opt, cutoff_count, deriv_parm_bf

      implicit none

      integer :: i0, ii, ijasci, istate, j
      integer :: l, ntmp, k
      real(dp), dimension(nparmj) :: tmp_ho
      real(dp), dimension(*) :: wt
      real(dp), dimension(*) :: wt_sqrt
      real(dp), dimension(*) :: psid
      real(dp), dimension(*) :: energy

      if(iforce_analy.gt.0.and.izvzb.eq.1) call force_store(l)

      if((method.ne.'sr_n').and.(method.ne.'lin_d').or.(ioptjas+ioptorb+ioptci+ioptbf.eq.0))return

      i0=1
      if(method.eq.'lin_d'.and.ioptjas+ioptorb.eq.0) i0=0

      if(l.gt.mconf) then
        print*, "l",l, "mconf", mconf
        print*, "vmc_nstep", vmc_nstep, "vmc_nblk_max", vmc_nblk_max
        call fatal_error('SR_STORE: l gt mconf')
      endif

      if (method.eq.'sr_n'.and.(ortho.eq.1.or.nstates.eq.1)) then ! for sr_n w/ ortho, or sr_n 1-state
        do istate=1,nstates
          if(nparmj /= 0) call dcopy(nparmj,gvalue(1,stoj(istate)),1,sr_o(1,l,istate),1)
          ntmp=max(nciterm-i0,0)
!         if (ntmp /= 0) call dcopy(ntmp,ci_o(1+i0,istate),1,sr_o(nparmj+1,l,istate),1)
          if (ntmp /= 0) then
            if(maxcsf(istate).gt.1) call dcopy(maxcsf(istate)-1,ci_o(1,istate),1,sr_o(nparmj+1,l,istate),1)
            if(maxcsf(istate).lt.nciterm) &
            call dcopy(nciterm-maxcsf(istate),ci_o(maxcsf(istate)+1,istate),1,sr_o(nparmj+maxcsf(istate),l,istate),1)
          endif
          ijasci=nparmj+ntmp
          if((ijasci+norbterm)*nstates.gt.mparm) call fatal_error('SR_STORE: iparm gt mparm')
          ii=ijasci
          if (norbterm /= 0) call dcopy(norbterm,orb_o(1,istate),1,sr_o(ii+1,l,istate),1)
          elocal(l,istate)=energy(istate)
          wtg(l,istate)=wt(istate)

          ii=ijasci+norbterm
          if (nparm_bf_opt /= 0) then
            if (ibf_opt_cutoff) then
              call dcopy(nparm_bf_opt,deriv_parm_bf(1),1,sr_o(ii+1,l,istate),1)
            else
              call dcopy(nparm_bf_opt,deriv_parm_bf(cutoff_count+1),1,sr_o(ii+1,l,istate),1)
            endif
          endif

          ii=ijasci+norbterm+nparm_bf_opt
          sr_o(ii+1,l,istate)=psid(istate)
          sr_o(ii+2,l,istate)=wt_sqrt(istate)


        enddo
      else !for lin_d or sr_n (in mix_n)
        if(nparmj /= 0) call dcopy(nparmj,gvalue(1,1),1,sr_o(1,l,1),1)
        ntmp=max(nciterm-i0,0)
        if (ntmp /= 0) call dcopy(ntmp,ci_o(1+i0,1),1,sr_o(nparmj+1,l,1),1)
        ijasci=nparmj+ntmp
        if(ijasci+nstates*norbterm+nstates.gt.mparm) call fatal_error('SR_STORE: iparm gt mparm')
        do istate=1,nstates
          ii=ijasci+(istate-1)*norbterm
          if (norbterm /= 0) call dcopy(norbterm,orb_o(1,istate),1,sr_o(ii+1,l,1),1)
          elocal(l,istate)=energy(istate)
          wtg(l,istate)=wt(istate)
          ii=ijasci+nstates*norbterm
          sr_o(ii+istate,l,1)=psid(istate)
        enddo
      endif

      nconf_n=l

      if(method.eq.'sr_n'.and.i_sr_rescale.eq.0.and.izvzb.eq.0.and.ifunc_omega.eq.0) return

! TO FIX: we are assuming optjas.ne.0 or optorb.ne.0 -> Otherwise, standard secular problem
      do j=1,nparmj
        tmp_ho(j)=denergy(j,1)+gvalue(j,1)*energy(1)
      enddo

      if(nparmj /= 0) call dcopy(nparmj,tmp_ho,1,sr_ho(1,l),1)

      if(ntmp /= 0) call dcopy(ntmp,ci_e(1+i0,1),1,sr_ho(nparmj+1,l),1)

      if(norbterm /= 0) call dcopy(norbterm,orb_ho(1,1),1,sr_ho(nparmj+ntmp+1,l),1)

      return
      end
!-----------------------------------------------------------------------
      subroutine select_ci_root(iroot)

      use csfs,    only: ccsf,ncsf
      use optwf_control, only: method
      use slater,  only: cdet,ndet
      use vmc_mod, only: stoj, stoo

      implicit none

      integer :: i, iadiag, icsf, iroot

      do i=1,ndet
        cdet(i,1,1)=cdet(i,iroot,1)
      enddo

      do icsf=1,ncsf
        ccsf(icsf,1,1)=ccsf(icsf,iroot,1)
      enddo

      if(method.ne.'lin_d') then
! Not in last micro-iteration of the sa_mix approach

        i=stoj(iroot)
        call copy_jastrow(1,i)
        i=stoo(iroot)
        call copy_lcao(1,i)

      endif

      return
      end

!-----------------------------------------------------------------------
end module
