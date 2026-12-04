! Origin: MoCafe_v2.00/src/clump_mod.f90, CSR search and sphere geometry.
! Ported to MoCHII on 2026-12-04; geometry resides in amr_grid and each
! CSR allocation has its own shared_owner. Population creation is separate.
module clump_mod
  use define, only : wp, int64, par
  use octree_mod, only : amr_grid
  use memory_mod, only : shared_owner, allocate_shared, free_shared, publish_shared, shared_host_rank
  use utility, only : abort_run
  implicit none
  private
  public :: clump_search_build, clump_release, ray_sphere_isect, clump_exit_dist, sphere_exit_dist
  public :: find_next_clump, next_clump_on_ray, active_set_at_point, clump_at_point, clump_root_counts
  type(shared_owner) :: search_owner(2)
  integer, pointer :: cg_start(:) => null(), cg_list(:) => null()
  integer :: cg_n = 0
  real(wp) :: cg_min = 0.0_wp, cg_width = 0.0_wp, cg_inverse = 0.0_wp
  integer(int64) :: root_calls = 0_int64, root_calls_accurate = 0_int64, root_calls_residual = 0_int64
contains
  pure integer function cg_cell_idx(i, j, k) result(icell)
    integer, intent(in) :: i, j, k
    icell = 1 + i + cg_n*(j + cg_n*k)
  end function cg_cell_idx

  ! Collectively build the shared spatial index from sphere centers and radii in code length.
  subroutine clump_search_build()
    integer :: ncells, total, icl, i, j, k, cell, lo(3), hi(3)
    integer, allocatable :: counts(:)
    integer(int64) :: registrations
    call clump_release()
    if (amr_grid%nleaf <= 0) call abort_run('clump search requires at least one sphere')
    if (.not. associated(amr_grid%cx) .or. .not. associated(amr_grid%cy) .or. &
        .not. associated(amr_grid%cz) .or. .not. associated(amr_grid%ch)) &
        call abort_run('clump search requires centers and radii')
    if (par%rmax <= 0.0_wp .or. any(amr_grid%ch <= 0.0_wp)) &
        call abort_run('clump search requires positive domain and clump radii')
    cg_n = min(512, max(32, int(real(amr_grid%nleaf,wp)**(1.0_wp/3.0_wp)) + 1))
    ncells = cg_n**3
    ! Padding keeps the entire physical sphere inside the search box,
    ! including starts exactly on the domain boundary.
    cg_min = -(par%rmax + maxval(amr_grid%ch))
    cg_width = -2.0_wp*cg_min/real(cg_n,wp)
    cg_inverse = 1.0_wp/cg_width
    call allocate_shared(search_owner(1), cg_start, [ncells+1])
    if (shared_host_rank() == 0) then
       allocate(counts(ncells), source=0)
       registrations = 0_int64
       do icl = 1, amr_grid%nleaf
          call clump_cell_range(icl, lo, hi)
          registrations = registrations + product(int(hi-lo+1,int64))
          ! The CSR offsets and the shared integer arrays use 32-bit indices.
          if (registrations >= int(huge(total),int64)) &
              call abort_run('clump search registrations exceed integer index range')
          do k = lo(3), hi(3)
             do j = lo(2), hi(2)
                do i = lo(1), hi(1)
                   cell = cg_cell_idx(i,j,k)
                   counts(cell) = counts(cell) + 1
                end do
             end do
          end do
       end do
       cg_start(1) = 1
       do cell = 1, ncells
          cg_start(cell+1) = cg_start(cell) + counts(cell)
       end do
    end if
    call publish_shared(search_owner(1:1))
    total = cg_start(ncells+1)-1
    call allocate_shared(search_owner(2), cg_list, [total])
    if (shared_host_rank() == 0) then
       counts = 0
       do icl = 1, amr_grid%nleaf
          call clump_cell_range(icl, lo, hi)
          do k = lo(3), hi(3)
             do j = lo(2), hi(2)
                do i = lo(1), hi(1)
                   cell = cg_cell_idx(i,j,k)
                   cg_list(cg_start(cell)+counts(cell)) = icl
                   counts(cell) = counts(cell)+1
                end do
             end do
          end do
       end do
       deallocate(counts)
    end if
    call publish_shared(search_owner(2:2))
  end subroutine clump_search_build

  pure subroutine clump_cell_range(icl, lo, hi)
    integer, intent(in) :: icl
    integer, intent(out) :: lo(3), hi(3)
    real(wp) :: center(3), radius, pad(3)
    center = [amr_grid%cx(icl), amr_grid%cy(icl), amr_grid%cz(icl)]
    radius = amr_grid%ch(icl)
    ! Expand only the candidate cells. Membership still uses the physical radius.
    pad = spacing(abs(center)+radius)
    lo = max(0, min(cg_n-1, floor((center-radius-pad-cg_min)*cg_inverse)))
    hi = max(0, min(cg_n-1, floor((center+radius+pad-cg_min)*cg_inverse)))
  end subroutine clump_cell_range

  ! Roots of |p + t k - center|^2 = R^2, from the start point p and the center
  ! as given (code length).  With r = p - center, a = k.k, b = r.k and the
  ! residual c = |r|^2 - R^2, the quarter discriminant D = b^2 - a c equals
  ! a R^2 - |r x k|^2.
  !
  ! binary64 branch.  r is formed with one rounding of each component, then
  ! D in the form with the smaller rounding scale: b^2 - a c near the surface
  ! (|c| << R^2, where a R^2 and |r x k|^2 cancel), a R^2 - |r x k|^2 far
  ! from a small sphere (|r| >> R, where b^2 and a c cancel).  Bounds on the
  ! absolute errors, with e = 8 epsilon (several roundings and the
  ! approximate division of -no-prec-div):
  !   E_c = e (|r|^2 + R^2),  E_b = e sqrt(a) |r|,
  !   E(b^2 - a c)     = 2 |b| E_b + a E_c + e (b^2 + a |c|),
  !   E(a R^2 - |r x k|^2) = 2 |r x k| E_b + e (a R^2 + |r x k|^2).
  ! The branch is used when its result is accurate: a miss when D < -E; a
  ! hit when E <= ROOT_RTOL D and E_c <= ROOT_RTOL |c| (the root c/q and the
  ! chord 2 sqrt(D)/a then carry a relative error below ROOT_RTOL = 1e-11,
  ! far below the 1e-10 relative depth tolerance of G-C2).
  !
  ! Near a surface (E_c > ROOT_RTOL |c|, within about 2e-4 R, where the sign
  ! of c rounds away in binary64: a start just inside a sphere of radius 1/8
  ! lost its chord of 7.6e-10) the residual c alone is recomputed in real128
  ! from the original operands, where r = p - center is exact; b and the
  ! rest stay in binary64 and the bounds are taken again.
  !
  ! Full real128 branch when the bounds still fail: near tangency, and for a
  ! sphere smaller than about 4e-4 of its distance.  Every product and sum
  ! keeps 113 bits, and the discriminant takes there too the form with the
  ! smaller rounding scale (a R^2 - |r x k|^2 for a distant sphere, whose
  ! b^2 - a c cancels even in real128).  The shares of the two real128 steps are counted
  ! (clump_root_counts) and reported by raytrace_clump_mod::clump_walk_report.
  ! A certain miss is decided first, without square roots, before b and c.
  !
  ! Returns the ordered signed roots entry <= exit, the forward chord
  ! exit - max(entry, 0) evaluated without subtracting the two roots (2
  ! sqrt(D)/a when entry > 0), and hit = exit > max(0, entry).
  subroutine sphere_roots(px, py, pz, cx, cy, cz, kx, ky, kz, radius, entry, exit, chord, hit)
    real(wp), intent(in) :: px, py, pz, cx, cy, cz, kx, ky, kz, radius
    real(wp), intent(out) :: entry, exit, chord
    logical, intent(out) :: hit
    real(wp), parameter :: E8 = 8.0_wp*epsilon(1.0_wp), ROOT_RTOL = 1.0e-11_wp
    real(wp) :: rx, ry, rz, a, b, rr, c, cross2, disc, err, err_c, err_b, err_near, err_far
    real(wp) :: q, root1, root2, sd
    entry = 0.0_wp; exit = 0.0_wp; chord = 0.0_wp; hit = .false.
    a = kx*kx + ky*ky + kz*kz
    if (a <= 0.0_wp) return
    root_calls = root_calls + 1_int64
    rx = px - cx;  ry = py - cy;  rz = pz - cz
    rr = rx*rx + ry*ry + rz*rz
    cross2 = (ry*kz-rz*ky)**2 + (rz*kx-rx*kz)**2 + (rx*ky-ry*kx)**2
    !--- a certain miss first, from a R^2 - |r x k|^2 and a bound free of
    !--- square roots (2 sqrt(x y) <= x + y); most calls end here.  Both
    !--- forms of D are the same number, so the sign of either decides.
    if (a*radius*radius - cross2 < -E8*(2.0_wp*cross2 + a*rr + a*radius*radius)) return
    b = rx*kx + ry*ky + rz*kz
    c = rr - radius*radius
    err_c = E8*(rr + radius*radius)
    if (b*b - a*c < -(E8*(2.0_wp*b*b + a*rr + a*abs(c)) + a*err_c)) return
    !--- near a surface the residual c is the only term that cancels:
    !--- recompute it in real128 from the original operands (r = p - center
    !--- is exact there), which leaves b and the rest in binary64
    if (err_c > ROOT_RTOL*abs(c)) then
       c = sphere_residual_real128(px, py, pz, cx, cy, cz, radius)
       err_c = 2.0_wp*epsilon(1.0_wp)*abs(c)
    end if
    !--- the sharper bounds of the header
    err_b = E8*sqrt(a*rr)
    err_near = 2.0_wp*abs(b)*err_b + a*err_c + E8*(b*b + a*abs(c))
    err_far = 2.0_wp*sqrt(cross2)*err_b + E8*(a*radius*radius + cross2)
    if (err_near <= err_far) then
       disc = b*b - a*c;  err = err_near
    else
       disc = a*radius*radius - cross2;  err = err_far
    end if
    if (disc < -err) return                       ! a certain miss
    if (disc <= 0.0_wp .and. err <= 0.0_wp) return  ! an exact tangent: no path
    if (err <= ROOT_RTOL*disc .and. err_c <= ROOT_RTOL*abs(c)) then
       sd = sqrt(disc)
       q = -b - sign(sd, b)
       root1 = q/a
       if (q == 0.0_wp) then
          root2 = root1
       else
          root2 = c/q
       end if
       entry = min(root1, root2)
       exit = max(root1, root2)
       hit = exit > max(0.0_wp, entry)
       if (.not. hit) return
       if (entry > 0.0_wp) then
          chord = 2.0_wp*sd/a
       else
          chord = exit
       end if
       return
    end if
    call sphere_roots_real128(px, py, pz, cx, cy, cz, kx, ky, kz, radius, entry, exit, chord, hit)
  end subroutine sphere_roots

  ! The residual |p - center|^2 - R^2 in real128 from the binary64 operands
  ! (p - center is exact there), rounded once to binary64.  Kept out of
  ! sphere_roots so that the binary64 path stays small.
  real(wp) function sphere_residual_real128(px, py, pz, cx, cy, cz, radius) result(c)
    !DIR$ ATTRIBUTES NOINLINE :: sphere_residual_real128
    real(wp), intent(in) :: px, py, pz, cx, cy, cz, radius
    integer, parameter :: QP = selected_real_kind(30)
    real(QP) :: rq(3)
    root_calls_residual = root_calls_residual + 1_int64
    rq = [real(px, QP) - real(cx, QP), real(py, QP) - real(cy, QP), real(pz, QP) - real(cz, QP)]
    c = real(sum(rq*rq) - real(radius, QP)**2, wp)
  end function sphere_residual_real128

  ! The roots, forward chord and hit of sphere_roots entirely in real128
  ! from the original operands, with the discriminant in the form chosen by
  ! rounding scale as in sphere_roots.
  subroutine sphere_roots_real128(px, py, pz, cx, cy, cz, kx, ky, kz, radius, entry, exit, chord, hit)
    !DIR$ ATTRIBUTES NOINLINE :: sphere_roots_real128
    real(wp), intent(in) :: px, py, pz, cx, cy, cz, kx, ky, kz, radius
    real(wp), intent(out) :: entry, exit, chord
    logical, intent(out) :: hit
    integer, parameter :: QP = selected_real_kind(30)
    real(QP) :: rq(3), kq(3), aq, bq, cqq, dq, sq, qq, r1, r2, x2, rr2, r2c
    entry = 0.0_wp; exit = 0.0_wp; chord = 0.0_wp; hit = .false.
    root_calls_accurate = root_calls_accurate + 1_int64
    rq = [real(px, QP) - real(cx, QP), real(py, QP) - real(cy, QP), real(pz, QP) - real(cz, QP)]
    kq = [real(kx, QP), real(ky, QP), real(kz, QP)]
    aq = sum(kq*kq)
    bq = sum(rq*kq)
    rr2 = sum(rq*rq)
    r2c = real(radius, QP)**2
    cqq = rr2 - r2c
    x2 = (rq(2)*kq(3)-rq(3)*kq(2))**2 + (rq(3)*kq(1)-rq(1)*kq(3))**2 + (rq(1)*kq(2)-rq(2)*kq(1))**2
    !--- the same choice of form as the binary64 path, by rounding scale:
    !--- b^2 - a c cancels for a distant small sphere (both terms near
    !--- a |r|^2; a sphere of radius 1e-13 at distance 0.5 lost its chord
    !--- here), a R^2 - |r x k|^2 cancels only near the surface, where
    !--- c = |r|^2 - R^2 (exact r) keeps b^2 - a c accurate
    if (bq*bq + aq*abs(cqq) <= aq*r2c + x2 + 2.0_QP*sqrt(x2*aq*rr2)) then
       dq = bq*bq - aq*cqq
    else
       dq = aq*r2c - x2
    end if
    if (dq <= 0.0_QP) return                      ! a tangent has zero path length
    sq = sqrt(dq)
    qq = -bq - sign(sq, bq)
    r1 = qq/aq
    if (qq == 0.0_QP) then
       r2 = r1
    else
       r2 = cqq/qq
    end if
    entry = real(min(r1, r2), wp)
    exit = real(max(r1, r2), wp)
    hit = max(r1, r2) > max(0.0_QP, min(r1, r2))
    if (.not. hit) return
    if (min(r1, r2) > 0.0_QP) then
       chord = real(2.0_QP*sq/aq, wp)
    else
       chord = real(max(r1, r2), wp)
    end if
  end subroutine sphere_roots_real128

  ! Numbers of sphere_roots evaluations on this rank (that reached the root
  ! stage or a miss decision), of those whose residual c was recomputed in
  ! real128, and of those that took the full real128 branch.
  subroutine clump_root_counts(total, accurate, residual)
    integer(int64), intent(out) :: total, accurate, residual
    total = root_calls;  accurate = root_calls_accurate;  residual = root_calls_residual
  end subroutine clump_root_counts

  ! Intersect the ray from (ox,oy,oz) with the sphere centered at (cx,cy,cz) of radius ch(icl).
  ! Coordinates and radii use code length. Use a unit direction for distances in code length.
  ! The ordered roots are signed ray parameters. A hit requires a positive forward chord;
  ! chord (optional) is that forward chord, exit - max(entry, 0), see sphere_roots.
  subroutine ray_sphere_isect(ox, oy, oz, kx, ky, kz, cx, cy, cz, icl, t_entry, t_exit, hit, chord)
    real(wp), intent(in) :: ox, oy, oz, kx, ky, kz, cx, cy, cz
    integer, intent(in) :: icl
    real(wp), intent(out) :: t_entry, t_exit
    logical, intent(out) :: hit
    real(wp), intent(out), optional :: chord
    real(wp) :: ch
    call sphere_roots(ox,oy,oz,cx,cy,cz,kx,ky,kz,amr_grid%ch(icl),t_entry,t_exit,ch,hit)
    if (present(chord)) chord = ch
  end subroutine ray_sphere_isect

  ! Return the forward exit distance in code length from inside sphere icl for a unit direction.
  ! An outward start on the surface or a tangent returns zero.
  real(wp) function clump_exit_dist(xp, yp, zp, kx, ky, kz, icl) result(distance)
    real(wp), intent(in) :: xp, yp, zp, kx, ky, kz
    integer, intent(in) :: icl
    real(wp) :: entry, exit
    logical :: hit
    call ray_sphere_isect(xp,yp,zp,kx,ky,kz,amr_grid%cx(icl),amr_grid%cy(icl), &
                          amr_grid%cz(icl),icl,entry,exit,hit)
    distance = max(0.0_wp,exit)
  end function clump_exit_dist

  ! Return the forward exit distance in code length from inside the rmax domain for a unit direction.
  ! An inward start on the boundary crosses the sphere. An outward or tangent start returns zero.
  real(wp) function sphere_exit_dist(xp, yp, zp, kx, ky, kz) result(distance)
    real(wp), intent(in) :: xp, yp, zp, kx, ky, kz
    real(wp) :: entry, exit, chord
    logical :: hit
    call sphere_roots(xp,yp,zp,0.0_wp,0.0_wp,0.0_wp,kx,ky,kz,par%rmax,entry,exit,chord,hit)
    distance = max(0.0_wp,exit)
  end function sphere_exit_dist

  ! Search from (xp,yp,zp) along a unit direction up to t_max in code length.
  ! Skip sphere skip_icl (zero skips none). A hit returns its index and entry and exit distances
  ! in code length, clipped to [0,t_max]. A containing sphere or an inward surface start has entry
  ! zero unless skipped. A miss returns found=false and zero index and distances.
  subroutine find_next_clump(xp, yp, zp, kx, ky, kz, skip_icl, t_max, t_entry, t_exit, icl_found, found)
    real(wp), intent(in) :: xp, yp, zp, kx, ky, kz, t_max
    integer, intent(in) :: skip_icl
    real(wp), intent(out) :: t_entry, t_exit
    integer, intent(out) :: icl_found
    logical, intent(out) :: found
    real(wp) :: t_chord
    call next_clump_on_ray(xp, yp, zp, 0.0_wp, kx, ky, kz, skip_icl, t_max, &
                           t_entry, t_exit, t_chord, icl_found, found)
  end subroutine find_next_clump

  ! The search of find_next_clump for a walk: the ray starts at (ox,oy,oz) and the walk has
  ! reached the distance t_origin along it; the search runs from ox + t_origin k.  The roots are
  ! taken on the ray from (ox,oy,oz) and shifted by t_origin, so the moved point adds no rounding
  ! to an intersection.  Distances returned are from the search point; t_chord is the forward
  ! chord from it, from one root evaluation (sphere_roots) when the entry is ahead.
  subroutine next_clump_on_ray(ox, oy, oz, t_origin, kx, ky, kz, skip_icl, t_max, &
                               t_entry, t_exit, t_chord, icl_found, found)
    real(wp), intent(in) :: ox, oy, oz, t_origin, kx, ky, kz, t_max
    integer, intent(in) :: skip_icl
    real(wp), intent(out) :: t_entry, t_exit, t_chord
    integer, intent(out) :: icl_found
    logical, intent(out) :: found
    real(wp) :: origin(3), direction(3), crossing(3), increment(3), d, te, tx, best, best_exit, best_chord
    real(wp) :: ch
    integer :: cell(3), stride(3), axis, p, icl, idx
    logical :: hit
    t_entry = 0.0_wp; t_exit = 0.0_wp; t_chord = 0.0_wp; icl_found = 0; found = .false.
    if (cg_n <= 0 .or. t_max < 0.0_wp) return
    origin = [ox + t_origin*kx, oy + t_origin*ky, oz + t_origin*kz]; direction = [kx,ky,kz]
    if (all(direction == 0.0_wp)) return
    cell = max(0,min(cg_n-1,floor((origin-cg_min)*cg_inverse)))
    do axis = 1, 3
       if (direction(axis) > 0.0_wp) then
          stride(axis) = 1
          crossing(axis) = (cg_min+real(cell(axis)+1,wp)*cg_width-origin(axis))/direction(axis)
          increment(axis) = cg_width/direction(axis)
       else if (direction(axis) < 0.0_wp) then
          stride(axis) = -1
          crossing(axis) = (cg_min+real(cell(axis),wp)*cg_width-origin(axis))/direction(axis)
          increment(axis) = -cg_width/direction(axis)
       else
          stride(axis) = 0
          crossing(axis) = huge(1.0_wp); increment(axis) = huge(1.0_wp)
       end if
    end do
    d = 0.0_wp; best = huge(1.0_wp); best_exit = 0.0_wp; best_chord = 0.0_wp
    do
       if (d > best .or. d > t_max) exit
       idx = cg_cell_idx(cell(1),cell(2),cell(3))
       do p = cg_start(idx), cg_start(idx+1)-1
          icl = cg_list(p)
          if (icl == skip_icl) cycle
          call sphere_roots(ox,oy,oz,amr_grid%cx(icl),amr_grid%cy(icl),amr_grid%cz(icl), &
                            kx,ky,kz,amr_grid%ch(icl),te,tx,ch,hit)
          if (.not. hit) cycle
          te = te - t_origin;  tx = tx - t_origin
          if (tx <= 0.0_wp) cycle                    ! behind the search point
          if (te < 0.0_wp) ch = tx                   ! the search point is inside
          te = max(0.0_wp,te)  ! Inward starts on a surface enter at zero.
          if (te < best .and. te <= t_max) then
             best = te; best_exit = tx; best_chord = ch; icl_found = icl
          end if
       end do
       axis = minloc(crossing,dim=1)
       d = crossing(axis)
       cell(axis) = cell(axis)+stride(axis)
       if (cell(axis) < 0 .or. cell(axis) >= cg_n) exit
       crossing(axis) = crossing(axis)+increment(axis)
    end do
    if (icl_found > 0) then
       found = .true.; t_entry = best; t_exit = min(best_exit,t_max)
       t_chord = max(0.0_wp, min(best_chord, t_max - best))
    end if
  end subroutine next_clump_on_ray

  ! List the indices of all closed spheres containing the point in code length.
  ! Return their count in n_active. Touching spheres can both contain a surface point.
  subroutine active_set_at_point(xp, yp, zp, active, n_active)
    real(wp), intent(in) :: xp, yp, zp
    integer, intent(out) :: active(:), n_active
    integer :: cell(3), idx, p, icl
    real(wp) :: rx, ry, rz
    n_active = 0
    if (cg_n <= 0) return
    cell = floor(([xp,yp,zp]-cg_min)*cg_inverse)
    if (any(cell < 0) .or. any(cell >= cg_n)) return
    idx = cg_cell_idx(cell(1),cell(2),cell(3))
    ! A sphere is registered in every cell of its closed bounding box;
    ! one cell suffices and each sphere occurs there exactly once.
    do p = cg_start(idx), cg_start(idx+1)-1
       icl = cg_list(p)
       rx = xp-amr_grid%cx(icl); ry = yp-amr_grid%cy(icl); rz = zp-amr_grid%cz(icl)
       if (rx*rx+ry*ry+rz*rz > amr_grid%ch(icl)**2) cycle
       if (n_active == size(active)) call abort_run('clump point membership exceeds output array size')
       n_active = n_active+1
       active(n_active) = icl
    end do
  end subroutine active_set_at_point

  ! Return the first containing sphere index for a point in code length, or zero in vacuum.
  ! A surface point belongs to the sphere. At a shared surface the first registered sphere wins.
  integer function clump_at_point(x, y, z) result(icl)
    real(wp), intent(in) :: x, y, z
    integer :: cell(3), idx, p, candidate
    icl = 0
    if (cg_n <= 0) return
    cell = floor(([x,y,z]-cg_min)*cg_inverse)
    if (any(cell < 0) .or. any(cell >= cg_n)) return
    idx = cg_cell_idx(cell(1),cell(2),cell(3))
    do p = cg_start(idx), cg_start(idx+1)-1
       candidate = cg_list(p)
       if ((x-amr_grid%cx(candidate))**2+(y-amr_grid%cy(candidate))**2+ &
           (z-amr_grid%cz(candidate))**2 > amr_grid%ch(candidate)**2) cycle
       icl = candidate
       return
    end do
  end function clump_at_point

  ! Collectively release both shared search arrays before releasing the sphere geometry.
  subroutine clump_release()
    call free_shared(search_owner(2),cg_list)
    call free_shared(search_owner(1),cg_start)
    cg_n = 0; cg_min = 0.0_wp; cg_width = 0.0_wp; cg_inverse = 0.0_wp
  end subroutine clump_release
end module clump_mod
