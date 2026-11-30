module vmc_f_mod
contains
      subroutine vmc
! Written by Cyrus Umrigar and Claudia Filippi

! Program to do variational Monte Carlo calculations on atoms and molecules.
! Various types of Metropolis moves can be done, including a few
! versions of directed Metropolis in spherical polar coordinates.

      use acuest_mod, only: acuest,zerest
      use config,  only: eold,psido,psijo,xold
      use control, only: mode
      use control_vmc, only: vmc_idump,vmc_irstar,vmc_nblk,vmc_nblkeq
      use control_vmc, only: vmc_nconf_new,vmc_nstep
      use dumper_mod, only: dumper,startr
      use error, only: fatal_error
      use finwrt_mod, only: finwrt
      use mc_configs, only: mc_configs_start,mc_configs_write
      use metrop_mov1_slat, only: metrop6
      use metrop_mov1_driftdif, only: metrop1
      use metrop_slat, only: metrop6_moveall
      use metrop_driftdif, only: metrop1_moveall
      use metropolis, only: imetro
      use mpitimer, only: elapsed_time
      use multiple_geo, only: iwftype,nforce,nwftype
      use pseudo,  only: nloc
      use rotqua_mod, only: rotqua
      use strech_mod, only: setup_force
#if defined(TREXIO_FOUND) && defined(QMCKL_FOUND)
      use trexio_read_data, only: prepare_qmckl
#endif
      use system,  only: nelec
      use m_force_analytic, only: current_block
      use custom_broadcast, only: bcast
      use mpiconf, only: wid

#if defined(HDF5_FOUND)
      use vmc_store_hdf5_mod, only: vmc_store_hdf5
      use vmc_restore_hdf5_mod, only: vmc_restore_hdf5
#endif

      implicit none

      integer :: i, ii, j, jj, l
      integer :: ngfmc
      character(len=8)  :: date
      character(len=10) :: time
      integer           :: hdf5_restart_funit, hdf5_restart_ios

      character(len=25) fmt

      if(nforce.gt.1) then
! force parameters
        call setup_force
       else
        nwftype=1
        iwftype(1)=1
      endif

#if defined(TREXIO_FOUND) && defined(QMCKL_FOUND)
      call prepare_qmckl()
#endif

! initialize the walker configuration
      call mc_configs_start
      if (vmc_nconf_new.eq.0) then
        ngfmc=2*vmc_nstep*vmc_nblk
       else
        ngfmc=(vmc_nstep*vmc_nblk+vmc_nconf_new-1)/vmc_nconf_new
      endif
      call elapsed_time("VMC : initial walker configuration : ")

! zero out estimators and averages
      if (vmc_irstar.ne.1) then
        call zerest
        call elapsed_time("VMC : zero out estimators and averages : ")
      endif

! check if restart flag is on. If so then read input from dumped data to restart
      if (vmc_irstar.eq.1) then
#if defined(HDF5_FOUND)
        call vmc_restore_hdf5("restart_vmc.hdf5")
#else
        open(10,err=401,form='unformatted',file='restart_vmc')
        goto 402
      401   call fatal_error('VMC: restart_vmc empty, not able to restart')
      402   rewind 10
        call startr
        close(10)
        call elapsed_time("VMC : reading restart files : ")
#endif
      endif

! if there are equilibrium steps to take, do them here
! skip equilibrium steps if restart run
      if (vmc_nblkeq.ge.1.and.vmc_irstar.ne.1) then
        current_block = 0
        l=0
        do i=1,vmc_nblkeq
          current_block = current_block + 1
          do j=1,vmc_nstep
            l=l+1
            if (nloc.gt.0) call rotqua
            if(imetro.eq.1) then
              if(mode.eq.'vmc_one_mpi') call metrop1(l,0)
              if(mode.eq.'vmc_all_mpi') call metrop1_moveall(l,0)
             else
              if(mode.eq.'vmc_one_mpi') call metrop6(l,0)
              if(mode.eq.'vmc_all_mpi') call metrop6_moveall(l,0)
            endif
          enddo

         call acuest
        enddo

! Equilibration steps done. Zero out estimators again.

        call elapsed_time("VMC : equilibrium CP : ")

        call zerest
      endif
! now do averaging steps

      current_block = 0
      l=0
      do i=1,vmc_nblk
        current_block = current_block + 1
        do j=1,vmc_nstep
          l=l+1
          if (nloc.gt.0) call rotqua
          if(imetro.eq.1) then
            if(mode.eq.'vmc_one_mpi') call metrop1(l,1)
            if(mode.eq.'vmc_all_mpi') call metrop1_moveall(l,1)
           else
            if(mode.eq.'vmc_one_mpi') call metrop6(l,1)
            if(mode.eq.'vmc_all_mpi') call metrop6_moveall(l,1)
          endif
! write out configuration for optimization/dmc/gfmc here
          if (mod(l,ngfmc).eq.0 .or. ngfmc.eq.1) then
            if(3*nelec.lt.100) then
              write(fmt,'(a1,i2,a21)')'(',3*nelec,'e18.8,i3,d12.4,f12.5)'
            else
              write(fmt,'(a1,i3,a21)')'(',3*nelec,'e18.8,i3,d12.4,f12.5)'
            endif
            write(7,fmt) ((xold(ii,jj),ii=1,3),jj=1,nelec), &
            int(sign(1.d0,psido(1))),log(dabs(psido(1)))+psijo,eold(1,1)
          endif
        enddo

        call acuest
      enddo

      call elapsed_time("VMC : all CP : ")

! write out last configuration to mc_configs_start
! call fin_reduce to write out additional files for efpci, embedding etc.
! collected over all the run and to reduce cum1 in mpi version
      call mc_configs_write
      call elapsed_time("writing configs to a file : ")

! print out final results
      call finwrt
      call elapsed_time("writing final results : ")

! if dump flag is on then dump out data for a restart
      if (vmc_idump.eq.1) then
#if defined(HDF5_FOUND)
        if (wid) call date_and_time(date=date, time=time)
        call bcast(date)
        call bcast(time)
        call vmc_store_hdf5("restart_vmc_"//date(1:4)//'-'//date(5:6)//'-'//date(7:8)//"-"//time(1:6)//".hdf5")
        ! Delete then recreate the fixed-name file so vmc_restore_hdf5 always finds the latest restart.
        ! HDF5 cannot truncate a previously-written filename while other HDF5 files are open,
        ! so we delete it via Fortran I/O first to bypass HDF5's name-tracking.
        if (wid) then
          open(newunit=hdf5_restart_funit, file='restart_vmc.hdf5', status='old', iostat=hdf5_restart_ios)
          if (hdf5_restart_ios == 0) close(hdf5_restart_funit, status='delete')
        endif
        call vmc_store_hdf5("restart_vmc.hdf5")
#else
        open(10,form='unformatted',file='restart_vmc')
        rewind 10
        call dumper
        close(10)
        call elapsed_time("dumping restart files : ")
#endif
      endif
      if(vmc_nconf_new.ne.0) close(7)

      return
      end
end module
