!=====================================================================
!     ****** LBE/propagation
!
!     COPYRIGHT
!       (c) 2000-2011 by CASPUR/G.Amati
!       (c) 2013-20?? by CINECA/G.Amati
!     NAME
!       propagation
!     DESCRIPTION
!       Simple wrapper for movef routine...
!       - movef (if -DORIGINAL)
!       - none  else
!     INPUTS
!       none
!     OUTPUT
!       none
!     TODO
!       
!     NOTES
!
!     *****
!=====================================================================
!
        subroutine propagation
!
        use timing
        use storage
#ifdef CUF
        use cuf_mod
#endif
#if defined(PROFILING) && defined(GPU_NATIVE)
        use bcond_gpu_mod, only : gpu_device_sync
#endif
!
        implicit none
!
#ifdef FUSED
! do nothing
#else
#ifdef PROFILING
! start timing
        call SYSTEM_CLOCK(countB0, count_rate, count_max)
        call time(tcountB0)
#endif
!
        call movef
!
#ifdef PROFILING
! stop timing
#ifdef GPU_NATIVE
! flush the async native kernels so the CPU timer captures real GPU time
        call gpu_device_sync()
#endif
#ifdef CUF
        call cuf_sync()
#endif
        call time(tcountB1)
        call SYSTEM_CLOCK(countB1, count_rate, count_max)
        time_move = time_move + real(countB1-countB0)/(count_rate)
        time_move1 = time_move1 + (tcountB1-tcountB0)
#endif
#endif
!
#ifdef DEBUG_2
        if(myrank == 0) then
           write(6,*) "DEBUG2: Exiting from sub. propagation"
        endif
#endif
!        
        end subroutine propagation
