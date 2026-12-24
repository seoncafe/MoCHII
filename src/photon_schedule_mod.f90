module photon_schedule_mod
! Global packet ip belongs to rank mod(ip-1,nproc). Within that rank the
! zero-based ordinal j maps to ip = rank+1 + j*nproc. Threads take cyclic
! ordinals or claim successive batches of them. The rank assignment is
! independent of the team sizes, including when they differ between ranks.
  use define, only : int64, mpar, par
  use utility, only : abort_run
  implicit none
  private
  public :: photon_schedule_begin, photon_schedule_next, photon_schedule_end

  integer(int64) :: first_ip, rank_stride, nlocal = 0, batch_size, claimed
  integer(int64) :: pass = 0, seen = -1, ordinal, stride, limit
  logical :: batches
  !$omp threadprivate(seen, ordinal, stride, limit)

contains

  ! Called outside the team for each launch stream.
  subroutine photon_schedule_begin(ntotal)
    integer(int64), intent(in) :: ntotal

    ! qmc_mod takes ip-1 and has 32 direction numbers in each dimension.
    if (par%launch_sequence == 'sobol' .and. ntotal > 2_int64**32) &
       call abort_run('Sobol launch exceeds 4294967296 packets in one stream (32-bit index ip-1).')
    first_ip = int(mpar%p_rank,int64) + 1
    rank_stride = mpar%nproc
    nlocal = 0
    if (ntotal >= first_ip) nlocal = (ntotal-first_ip)/rank_stride + 1
    batches = par%use_master_slave
    batch_size = max(1_int64, int(par%num_send_at_once,int64))
    claimed = 0
    pass = pass + 1
  end subroutine photon_schedule_begin

  logical function photon_schedule_next(ip) result(more)
!$  use omp_lib, only : omp_get_thread_num, omp_get_num_threads
    integer(int64), intent(out) :: ip

    ip = 0
    more = .false.
    if (nlocal == 0) return
    ! Start each thread at its first request, including after an empty pass.
    if (seen /= pass) then
       seen = pass
       ordinal = 0
       stride = 1
       limit = 0
       if (.not. batches) then
!$        ordinal = omp_get_thread_num()
!$        stride = omp_get_num_threads()
          limit = nlocal
       end if
    end if
    if (ordinal >= limit) then
       if (.not. batches) return
       ! Reserve only the remaining ordinals in the final partial batch.
       !$omp critical (photon_batch)
       ordinal = claimed
       claimed = claimed + min(batch_size, nlocal - claimed)
       limit = claimed
       !$omp end critical (photon_batch)
       if (ordinal >= limit) return
    end if
    ip = first_ip + ordinal*rank_stride
    ordinal = ordinal + min(stride, limit-ordinal)
    more = .true.
  end function photon_schedule_next

  ! The caller has joined all threads before closing the pass.
  subroutine photon_schedule_end()
    nlocal = 0
  end subroutine photon_schedule_end

end module photon_schedule_mod
