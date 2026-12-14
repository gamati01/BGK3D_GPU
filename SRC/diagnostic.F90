!=====================================================================
!     ****** LBE/diagnostic
!
!     COPYRIGHT
!       (c) 2000-2011 by CASPUR/G.Amati
!       (c) 2013-20?? by CINECA/G.Amati
!     NAME
!       diagnostic
!     DESCRIPTION
!       Simple wrapper for different diagnostic routines..
!     INPUTS
!       itime,ivtim,icheck,itsave
!     OUTPUT
!       none
!     TODO
!       
!     NOTES
!
!     *****
!=====================================================================
!
        subroutine diagnostic(itime,ivtim,icheck,itsave)
!
        use storage
#ifdef GPU_EXPLICIT
        use gpu_mem_mod
#endif
#ifdef CUF
        use cuf_mod
#endif
        use timing
#ifdef GPU_NATIVE
        use bcond_gpu_mod, only : gpu_device_sync
#endif
        implicit none
!
        integer, INTENT(IN) :: itime,ivtim,icheck,itsave
!
! get macroscopic values
!
        if (mod(itime,ivtim).eq.0) then
!
#ifdef PROFILING
! start timing...
           call SYSTEM_CLOCK(countA0, count_rate, count_max)
!           
           call time(tcountA0)
#endif
!
#ifdef GPU_NATIVE
! native kernels ran on the default stream without a per-step barrier;
! flush them before the host pulls the field back for the VTK output.
        call gpu_device_sync()
#endif
#ifdef CUF
        call cuf_sync()
#endif
#ifdef OFFLOAD
!$omp target update from(a01,a02,a03,a04,a05,a06,a07,a08,a09,a10, & 
!$omp&                   a11,a12,a13,a14,a15,a16,a17,a18,a19)
#endif
#ifdef CUF
       call cuf_d2h_a()
#endif
#ifdef GPU_EXPLICIT
       call gpu_d2h_a()
#endif
#if defined(OPENACC) && defined(GPU_NATIVE)
! native CUDA collision writes the device copy; pull it back to the host
! before the VTK output reads the field (mirrors the OFFLOAD update above).
!$acc update self(a01,a02,a03,a04,a05,a06,a07,a08,a09,a10, &
!$acc&            a11,a12,a13,a14,a15,a16,a17,a18,a19)
#endif
# ifdef NO_BINARY
           call vtk_xy(itime)
# else           
           call vtk_xy_bin(itime,n/2)
           call vtk_xz_bin(itime,m/2)
           call vtk_yz_bin(itime,l/2)
           call vtk_om_xy_bin(itime,n/2)
# endif           
!
#ifdef PROFILING
! stop timing
           call time(tcountA1)
           call SYSTEM_CLOCK(countA1, count_rate, count_max)
           time_dg = time_dg + real(countA1-countA0)/(count_rate)
           time_dg1 = time_dg1 + (tcountA1-tcountA0)
#endif
!
        end if
!
        if (mod(itime,icheck).eq.0) then
!
#ifdef PROFILING
! start timing...
           call SYSTEM_CLOCK(countA0, count_rate, count_max)
!           
           call time(tcountA0)
#endif
!
#ifdef GPU_NATIVE
! flush the default-stream native kernels before the host-side checks.
        call gpu_device_sync()
#endif
#ifdef CUF
        call cuf_sync()
#endif
#ifdef OFFLOAD
!$omp target update from(a01,a02,a03,a04,a05,a06,a07,a08,a09,a10, & 
!$omp&                   a11,a12,a13,a14,a15,a16,a17,a18,a19)
#endif
#ifdef CUF
       call cuf_d2h_a()
#endif
#ifdef GPU_EXPLICIT
       call gpu_d2h_a()
#endif
#if defined(OPENACC) && defined(GPU_NATIVE)
! native CUDA collision writes the device copy; pull it back to the host
! before the host-side checks read the field (mirrors the OFFLOAD update).
!$acc update self(a01,a02,a03,a04,a05,a06,a07,a08,a09,a10, &
!$acc&            a11,a12,a13,a14,a15,a16,a17,a18,a19)
#endif
           call diagno(itime)
#ifdef TGV3D
           call dissipation(itime)
           call probe(itime,l/3,m/5,n/3)
!           call vtk_3d_bin(itime)
#else           
           call probe(itime,l/2,m/2,n/2)
#endif
!           
!           call varm(itime)
           call prof_i(itime,m/2,n/2)
           call prof_j(itime,l/2,n/2)
           call prof_k(itime,l/2,m/2)
!
! global probe:  Set value for VonKarman streets check with OF
!           call probe(itime,(32*l/50),(m/2),n/2)

#ifdef DRAG
           call draglift(itime,333)
#endif
!
!           call flush(61)            ! flush prof_i.dat
!           call flush(68)            ! flush probe.dat
!           call flush(88)            ! flush fort.88 (convergence)
!
#ifdef PROFILING
! stop timing
           call time(tcountA1)
           call SYSTEM_CLOCK(countA1, count_rate, count_max)
           time_dg = time_dg + real(countA1-countA0)/(count_rate)
           time_dg1 = time_dg1 + (tcountA1-tcountA0)
#endif
!
        endif   ! closing if with icheck 
!
        if (mod(itime,itsave).eq.0) then
!
           call save(itime)
!
        endif
!
#ifdef DEBUG_2
        if(myrank == 0) then
           if (mod(itime,icheck).eq.0) then
!              write(6,*) "DEBUG2: Exiting from sub. diagnostic", itime
!              write(6,*) "DEBUG2", int(2.0*l/5.0),int(m/2.0)
!              write(6,*) "DEBUG2", icoord, jcoord
!              write(6,*) "DEBUG2", radius, delta
!              write(6,*) "DEBUG2", istart, istop 
!              write(6,*) "DEBUG2", jstart, jstop 
!              write(6,*) "DEBUG2", fluxX, fluxY
           else
              write(6,*) "DEBUG2: Exiting from sub. diagnostic", itime
           endif
        endif
#endif
!
        end subroutine diagnostic
