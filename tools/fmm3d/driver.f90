! tools/fmm3d/driver.f90: the FMM3D side of the comparison of Phase 6 T9 (C6.8;
! docs/design/optimisation.md §8.1). Built by tools/fmm3d/build.sh against FMM3D's static
! library, outside the workspace; never linked into a crate.
!
!     fmm3d_driver PROBLEM PREFIX EPS[,EPS...] CALLS WARMUP VEC [FULL]
!
! PROBLEM is a problem file of `tetraleaf-bench --write-problem` (tetraleaf-bench/src/problem.rs:
! the points and m charge vectors of a `scaling` workload, the sampled targets, the
! direct sum there). For every EPS in the list (FMM3D's requested precision; the tokens
! name the output files) the driver
!   1. times FMM3D's own setup once, apart from the evaluation: its subdivision rule
!      (`lndiv`), the tree (`pts_tree_mem`, `pts_tree_build`) and the sort of the points
!      into it (`pts_tree_sort`), called as `lfmm3d` calls them (FMM3D has no setup that
!      outlives a call: each call repeats it, so the call times below include it);
!   2. runs WARMUP untimed calls, then CALLS timed calls of the sources-only charge
!      interface with gradients, `lfmm3d_s_c_g`, one per charge vector 1 ... CALLS
!      (CALLS <= m); with CALLS = m it writes φ and ∇φ at the sampled targets to
!      PREFIX-eps<EPS>.out (tetraleaf-bench/src/problem.rs, "The output file");
!      with FULL = 1 (and CALLS = m) also φ and ∇φ at every point to
!      PREFIX-eps<EPS>.full.out (the full output file of tetraleaf-bench/src/problem.rs), for
!      the cross-check of the two codes' outputs (`tetraleaf-bench --compare`);
!   3. with VEC = 1, one timed call of the vectorised interface `lfmm3d_s_c_g_vec` with
!      nd = m densities, written to PREFIX-eps<EPS>.vec.out.
! It prints one `fmm3d:` line of key=value fields per EPS (the times in seconds by
! `omp_get_wtime`, the threads `omp_get_max_threads`); `tetraleaf-bench --check-output`
! measures the output files.
!
! The normalisation is checked first, on two unit charges at distance 1: CONVENTIONS §3.1
! takes φ = q/(4π r) and ∇φ = −q (x − y)/(4π r³). FMM3D up to v2.0.0 computed q/r
! (without the 1/(4π)), v2.1.0 computes q/(4π r) (its lfmm3d.f: "We use
! 1/(4\pi)*(1/r)"); the driver
! scales by what the check finds (1 or 1/(4π)) and stops on anything else.
!
! Helmholtz (CH1.4; docs/helmholtz/tasks/CH1.4.md), selected by the first argument; the
! Laplace usage above is unchanged:
!
!     fmm3d_driver helmholtz-check
!     fmm3d_driver helmholtz PROBLEM PREFIX ZK_RE ZK_IM TOKEN[,TOKEN...] [REPEAT [FULL]]
!
! helmholtz-check is the two-point check of proposal §9.2 against the draft §3.15
! (docs/helmholtz/conventions-3.15-draft.md, item 1): charges q1 = 0.3 − 0.7i at
! x1 = (0,0,0) and q2 = 1 at x2 = (1,0,0); with E = e^{ik}/(4π) the draft has
! φ(x1) = q2 E, ∇φ(x1) = q2 (1 − ik) E (1,0,0), φ(x2) = q1 E, ∇φ(x2) = q1 (ik − 1) E (1,0,0)
! (φ = Σ q G_k, G_k = e^{ik r}/(4π r), the gradient in the target). It runs
! `hfmm3d_s_c_g` (eps 1e-12) and `h3ddirectcg` for k = 1, 2.5, 1 + 0.5i, 2.5 + i, 0.5i, 3i,
! prints one `helmholtz-check:` line of raw values per routine and k, and stops (status 1)
! unless every value is the draft's to 1e-12 relative; for the record only (outside the
! draft's branch Im k ≥ 0, Re k ≥ 0) also k = 1 − 0.5i and k = −1, marked `record`.
!
! helmholtz runs the check, then reads PROBLEM, a little-endian stream file:
!   'NDFMMHP1', int64 n, s, t, seed; real(8) sources(3,n); complex(16) charges(n) as
!   (re, im) pairs; int64 sampled(s), 0-based source indices; real(8) targets(3,t)
! and for every TOKEN, `direct` (FMM3D's `h3ddirectcg`, thresh 1e-300, so that only
! coincident points are dropped) or an eps (`hfmm3d_s_c_g`, or `hfmm3d_st_c_g` when
! t > 0; REPEAT calls, default 1, the fastest timed), writes PREFIX-<TOKEN>.out:
!   'NDFMMHO1', int64 s, t; complex(16) pot(s), grad(3,s) at the sampled sources (the self
!   term dropped), pottarg(t), gradtarg(3,t) at the targets
! and prints one `helmholtz:` line (seconds by `omp_get_wtime`, FMM3D's setup included).
! Since Helmholtz CH4.5 the line ends in `tree_s=`, FMM3D's setup timed once per eps token,
! apart from the calls (`hndiv` of the linked build, `pts_tree_mem`, `pts_tree_build` and
! `pts_tree_sort`, called as `hfmm3d` calls them), and the `helmholtz: problem` line names the
! OpenMP binding (`omp_get_proc_bind` and the environment's OMP_PROC_BIND and OMP_PLACES).
! With FULL = 1 (Helmholtz CH3.6, the full-target crosscheck) every eps token also writes
! PREFIX-<TOKEN>.full.out:
!   'NDFMMHF1', int64 n; complex(16) pot(n), grad(3,n) at every source (self term dropped)
! FMM3D's values are written as they come: the check shows they need no scale.
!
! Dipoles (Helmholtz CH9.0b2; CONVENTIONS §3.15, "Dipole sources"):
!
!     fmm3d_driver helmholtz-dipole-check
!
! is the two-point check of FMM3D's dipoles against §3.15: dipvec v = (0.3 − 0.7i, 0.2 + 0.1i,
! −0.5 + 0.4i) at x2 = (1,0,0) and a zero moment at x1 = (0,0,0); with E = e^{ik}/(4π) §3.15
! (d = v, w = x1 − x2) has φ(x1) = −v_x (1 − ik) E and ∇φ(x1) = E (v_x (k² − 2 + 2ik),
! (1 − ik) v_y, (1 − ik) v_z), and φ(x2) = 0, ∇φ(x2) = 0. It runs `hfmm3d_s_d_g` (eps 1e-12)
! and `h3ddirectdg` for k = 1, 2.5, 1 + 0.5i, 2.5 + i, 0.5i, 3i, prints one
! `helmholtz-dipole-check:` line per routine and k, and stops (status 1) unless every value is
! §3.15's to 1e-12 relative (x2's zero to 1e-15 of |E| |v|). The `helmholtz` mode also reads a
! problem with dipoles, magic 'NDFMMHD1':
!   'NDFMMHD1', int64 n, s, t, seed, kind (1 dipoles, 2 charges and dipoles); real(8)
!   sources(3,n); complex(16) charges(n) for kind 2 only; complex(16) dipvec(3,n); int64
!   sampled(s); no targets (t = 0)
! runs this check after the charges' one, and calls `hfmm3d_s_d_g` (kind 1) or `hfmm3d_s_cd_g`
! (kind 2), and for `direct` `h3ddirectdg` or `h3ddirectcdg`; its outputs are the charges'.
!
! Several vectors and potentials only (Helmholtz CH9.1a2a): the `helmholtz` mode takes a ninth
! argument PG, 2 (gradients, the default) or 1 (potentials only),
!
!     fmm3d_driver helmholtz PROBLEM PREFIX ZK_RE ZK_IM TOKEN[,TOKEN...] [REPEAT [FULL [PG]]]
!
! and reads a problem of m charge vectors, magic 'NDFMMHV1':
!   'NDFMMHV1', int64 n, s, t = 0, seed, m; real(8) sources(3,n); complex(16) charges(m,n)
!   (FMM3D's charge(nd,n)); int64 sampled(s)
! A problem of m vectors or PG = 1 calls `hfmm3d_s_c_g_vec` (PG 2), `hfmm3d_s_c_p` (one vector,
! PG 1) or `hfmm3d_s_c_p_vec` (PG 1) with nd = m, and for `direct` `h3ddirectcg` or `h3ddirectcp`
! with nd = m; dipoles and targets keep one vector with gradients. It writes
!   'NDFMMHO2', int64 s, t = 0, m, pg; complex(16) pot(m,s), and grad(m,3,s) where pg = 2
! (and with FULL = 1 'NDFMMHF2', int64 n, m, pg; pot(m,n), grad(m,3,n) where pg = 2), the
! `helmholtz: problem` line naming vectors= and pg=; one vector with gradients keeps the files
! above byte for byte. Before such a problem it runs
!
!     fmm3d_driver helmholtz-vec-check
!
! (also on its own): 200 sources, 3 complex charge vectors, k = 2.5 + 0.5i, eps 1e-12;
! `hfmm3d_s_c_g_vec` against three `hfmm3d_s_c_g` calls, `hfmm3d_s_c_p` against `hfmm3d_s_c_g`'s
! potential and `hfmm3d_s_c_p_vec` against the three; one `helmholtz-vec-check:` line per
! comparison with its largest difference over the largest value, and status 1 unless each is
! at most 1e-12.
program fmm3d_driver
  use omp_lib
  implicit none
  character(len=4096) :: problem, prefix, list, token, arg
  character(len=8) :: magic
  integer(8) :: header(5), n, m, s, calls, warmup, vec, full, i, j, k, c, ier
  integer(8) :: ndiv, idivflag, nterms, nlevels, nboxes, ltree, iptr(8)
  integer(8) :: nlmin, nlmax, ifunif, iper, zero
  integer(8), allocatable :: idx(:), itree(:), isrc(:), isrcse(:,:)
  real(8), allocatable :: src(:,:), chg(:,:), q(:), pot(:), grad(:,:)
  real(8), allocatable :: potv(:,:), gradv(:,:,:), out(:,:,:), times(:), every(:,:,:)
  real(8), allocatable :: centers(:,:), boxsize(:)
  real(8) :: eps, scale, t0, t1, tree_s, vec_s, targ(3)
  real(8) :: two(3,2), qtwo(2), ptwo(2), gtwo(3,2)
  real(8), parameter :: pi = 3.14159265358979323846d0
  integer :: start, comma, unit

  if (command_argument_count() >= 1) then
    call get_command_argument(1, arg)
    if (arg == 'helmholtz-check') then
      if (.not. helmholtz_check()) stop 1
      stop
    else if (arg == 'helmholtz-dipole-check') then
      if (.not. helmholtz_dipole_check()) stop 1
      stop
    else if (arg == 'helmholtz-vec-check') then
      if (.not. helmholtz_vec_check()) stop 1
      stop
    else if (arg == 'helmholtz') then
      call helmholtz_run()
      stop
    end if
  end if
  if (command_argument_count() /= 6 .and. command_argument_count() /= 7) then
    print '(a)', 'usage: fmm3d_driver PROBLEM PREFIX EPS[,EPS...] CALLS WARMUP VEC [FULL]'
    print '(a)', '       fmm3d_driver helmholtz-check'
    print '(a)', '       fmm3d_driver helmholtz-dipole-check'
    print '(a)', '       fmm3d_driver helmholtz-vec-check'
    print '(a)', '       fmm3d_driver helmholtz PROBLEM PREFIX ZK_RE ZK_IM TOKEN[,TOKEN...] [REPEAT [FULL [PG]]]'
    stop 2
  end if
  call get_command_argument(1, problem)
  call get_command_argument(2, prefix)
  call get_command_argument(3, list)
  call get_command_argument(4, arg)
  read (arg, *) calls
  call get_command_argument(5, arg)
  read (arg, *) warmup
  call get_command_argument(6, arg)
  read (arg, *) vec
  full = 0
  if (command_argument_count() == 7) then
    call get_command_argument(7, arg)
    read (arg, *) full
  end if

  ! The normalisation: unit charges at (0,0,0) and (1,0,0); at the first point
  ! φ = 1/(4π) and ∇φ = (1/(4π), 0, 0) in CONVENTIONS §3.1.
  two = 0
  two(1,2) = 1
  qtwo = 1
  call lfmm3d_s_c_g(1d-6, 2_8, two, qtwo, ptwo, gtwo, ier)
  scale = (1 / (4 * pi)) / ptwo(1)
  if (abs(scale - 1) > 1d-12 .and. abs(scale * 4 * pi - 1) > 1d-12) then
    print '(a,es23.15)', 'fmm3d: unknown normalisation: two-point potential ', ptwo(1)
    stop 1
  end if
  if (abs(gtwo(1,1) * scale * 4 * pi - 1) > 1d-12 .or. abs(gtwo(2,1)) > 1d-15 &
      .or. abs(gtwo(3,1)) > 1d-15) then
    print '(a,3es23.15)', 'fmm3d: unexpected two-point gradient ', gtwo(:,1)
    stop 1
  end if
  print '(a,es23.15,a,es23.15,a,es23.15)', 'fmm3d: normalisation two_point_pot=', ptwo(1), &
      ' two_point_grad_x=', gtwo(1,1), ' scale=', scale

  ! The problem file (little-endian, as every machine of the comparison).
  open (newunit=unit, file=problem, access='stream', form='unformatted', status='old', &
      action='read')
  read (unit) magic
  if (magic /= 'NDFMMPB1') then
    print '(a)', 'fmm3d: not a problem file: '//trim(problem)
    stop 1
  end if
  read (unit) header
  n = header(1)
  m = header(2)
  s = header(3)
  allocate (src(3,n), chg(m,n), idx(s))
  read (unit) src
  read (unit) chg
  read (unit) idx
  close (unit)
  if (calls < 0 .or. calls > m .or. warmup < 0) then
    print '(a)', 'fmm3d: CALLS must be in 0 ... m and WARMUP at least 0'
    stop 2
  end if
  print '(a,i0,a,i0,a,i0,a,i0,a,i0)', 'fmm3d: problem n=', n, ' vectors=', m, ' sampled=', &
      s, ' seed=', header(4), ' distribution=', header(5)

  allocate (q(n), pot(n), grad(3,n), out(4,m,s), times(max(calls, 1_8)))
  if (full == 1) allocate (every(4,m,n))
  start = 1
  do while (start <= len_trim(list))
    comma = index(list(start:), ',')
    if (comma == 0) then
      token = list(start:len_trim(list))
      start = len_trim(list) + 1
    else
      token = list(start:start + comma - 2)
      start = start + comma
    end if
    read (token, *) eps

    ! 1. FMM3D's setup, as lfmm3d does it for sources only with gradients.
    call l3dterms(eps, nterms)
    zero = 0
    nlmin = 0
    nlmax = 51
    ifunif = 0
    iper = 0
    t0 = omp_get_wtime()
    call lndiv(eps, n, zero, 1_8, 0_8, 2_8, 0_8, ndiv, idivflag)
    call pts_tree_mem(src, n, targ, zero, idivflag, ndiv, nlmin, nlmax, iper, ifunif, &
        nlevels, nboxes, ltree)
    allocate (itree(ltree), boxsize(0:nlevels), centers(3,nboxes))
    call pts_tree_build(src, n, targ, zero, idivflag, ndiv, nlmin, nlmax, iper, ifunif, &
        nlevels, nboxes, ltree, itree, iptr, centers, boxsize)
    allocate (isrcse(2,nboxes), isrc(n))
    call pts_tree_sort(n, src, itree, ltree, nboxes, nlevels, iptr, centers, isrc, isrcse)
    t1 = omp_get_wtime()
    tree_s = t1 - t0
    deallocate (itree, boxsize, centers, isrcse, isrc)

    ! 2. One density per call.
    do i = 1, warmup
      q = chg(1,:)
      call lfmm3d_s_c_g(eps, n, src, q, pot, grad, ier)
      call failed(ier)
    end do
    do k = 1, calls
      q = chg(k,:)
      t0 = omp_get_wtime()
      call lfmm3d_s_c_g(eps, n, src, q, pot, grad, ier)
      t1 = omp_get_wtime()
      call failed(ier)
      times(k) = t1 - t0
      do j = 1, s
        i = idx(j) + 1
        out(1,k,j) = pot(i) * scale
        out(2:4,k,j) = grad(:,i) * scale
      end do
      if (full == 1) then
        do i = 1, n
          every(1,k,i) = pot(i) * scale
          every(2:4,k,i) = grad(:,i) * scale
        end do
      end if
    end do
    if (calls == m) call write_output(trim(prefix)//'-eps'//trim(token)//'.out')
    if (calls == m .and. full == 1) call write_full(trim(prefix)//'-eps'//trim(token)//'.full.out')
    call sort(times(1:calls))

    ! 3. Every density in one call.
    vec_s = -1
    if (vec == 1) then
      allocate (potv(m,n), gradv(m,3,n))
      t0 = omp_get_wtime()
      call lfmm3d_s_c_g_vec(m, eps, n, src, chg, potv, gradv, ier)
      t1 = omp_get_wtime()
      call failed(ier)
      vec_s = t1 - t0
      do j = 1, s
        i = idx(j) + 1
        do k = 1, m
          out(1,k,j) = potv(k,i) * scale
          do c = 1, 3
            out(1 + c,k,j) = gradv(k,c,i) * scale
          end do
        end do
      end do
      deallocate (potv, gradv)
      call write_output(trim(prefix)//'-eps'//trim(token)//'.vec.out')
    end if

    write (*, '(a,a,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,f0.6,a,i0,a,i0)', advance='no') &
        'fmm3d: eps=', trim(token), ' n=', n, ' threads=', omp_get_max_threads(), &
        ' nterms=', nterms, ' ndiv=', ndiv, ' nlevels=', nlevels, ' nboxes=', nboxes, &
        ' tree_s=', tree_s, ' calls=', calls, ' warmup=', warmup
    if (calls > 0) then
      write (*, '(a,f0.6,a,f0.6,a,f0.6)', advance='no') ' call_min_s=', times(1), &
          ' call_median_s=', median(times(1:calls)), ' call_max_s=', times(calls)
    end if
    if (vec == 1) write (*, '(a,i0,a,f0.6)', advance='no') ' vec_nd=', m, ' vec_s=', vec_s
    if (calls == m) write (*, '(a,a)', advance='no') ' out=', &
        trim(prefix)//'-eps'//trim(token)//'.out'
    if (calls == m .and. full == 1) write (*, '(a,a)', advance='no') ' full_out=', &
        trim(prefix)//'-eps'//trim(token)//'.full.out'
    if (vec == 1) write (*, '(a,a)', advance='no') ' vec_out=', &
        trim(prefix)//'-eps'//trim(token)//'.vec.out'
    write (*, '(a)') ''
    flush (6)
  end do

contains

  subroutine failed(code)
    integer(8), intent(in) :: code
    if (code /= 0) then
      print '(a,i0)', 'fmm3d: the call failed, ier = ', code
      stop 1
    end if
  end subroutine failed

  subroutine write_output(path)
    character(len=*), intent(in) :: path
    integer :: u
    open (newunit=u, file=path, access='stream', form='unformatted', status='replace', &
        action='write')
    write (u) 'NDFMMOU1', m, s, out
    close (u)
  end subroutine write_output

  subroutine write_full(path)
    character(len=*), intent(in) :: path
    integer :: u
    open (newunit=u, file=path, access='stream', form='unformatted', status='replace', &
        action='write')
    write (u) 'NDFMMFU1', m, n, every
    close (u)
  end subroutine write_full

  ! Insertion sort, ascending: a few call times.
  subroutine sort(a)
    real(8), intent(inout) :: a(:)
    integer :: p, r
    real(8) :: v
    do p = 2, size(a)
      v = a(p)
      r = p - 1
      do while (r >= 1)
        if (a(r) <= v) exit
        a(r + 1) = a(r)
        r = r - 1
      end do
      a(r + 1) = v
    end do
  end subroutine sort

  real(8) function median(a)
    real(8), intent(in) :: a(:)
    integer :: h
    h = size(a)
    if (mod(h, 2) == 1) then
      median = a(h / 2 + 1)
    else
      median = (a(h / 2) + a(h / 2 + 1)) / 2
    end if
  end function median

  ! The two-point check of the header against the draft §3.15; true when every draft case
  ! matches.
  logical function helmholtz_check()
    complex(8) :: zks(8), zk, q(2), pot(2), grad(3,2), e, want(4), got(4)
    real(8) :: x(3,2), rel, side
    integer(8) :: ier
    integer :: c, r
    logical :: record, ok
    character(len=12) :: routine
    real(8), parameter :: pi = 3.14159265358979323846d0

    zks = [(1d0, 0d0), (2.5d0, 0d0), (1d0, 0.5d0), (2.5d0, 1d0), (0d0, 0.5d0), &
        (0d0, 3d0), (1d0, -0.5d0), (-1d0, 0d0)]
    x = 0
    x(1,2) = 1
    q = [(0.3d0, -0.7d0), (1d0, 0d0)]
    helmholtz_check = .true.
    do c = 1, size(zks)
      zk = zks(c)
      record = c > 6
      e = exp((0d0, 1d0) * zk) / (4 * pi)
      want = [q(2) * e, q(2) * (1 - (0d0, 1d0) * zk) * e, q(1) * e, &
          q(1) * ((0d0, 1d0) * zk - 1) * e]
      do r = 1, 2
        pot = 0
        grad = 0
        if (r == 1) then
          routine = 'hfmm3d_s_c_g'
          call hfmm3d_s_c_g(1d-12, zk, 2_8, x, q, pot, grad, ier)
          call failed(ier)
        else
          routine = 'h3ddirectcg'
          call h3ddirectcg(1_8, zk, x, q, 2_8, x, 2_8, pot, grad, 1d-300)
        end if
        got = [pot(1), grad(1,1), pot(2), grad(1,2)]
        rel = maxval(abs(got - want) / abs(want))
        side = maxval(abs(grad(2:3,:))) / abs(e)
        ok = rel <= 1d-12 .and. side <= 1d-15
        write (*, '(a,2es24.16,a,a)', advance='no') 'helmholtz-check: zk=', zk, &
            ' routine=', trim(routine)
        write (*, '(a,2es24.16,a,6es24.16)', advance='no') ' pot1=', pot(1), ' grad1=', &
            grad(:,1)
        write (*, '(a,2es24.16,a,6es24.16)', advance='no') ' pot2=', pot(2), ' grad2=', &
            grad(:,2)
        write (*, '(a,es10.3,a,es10.3)', advance='no') ' rel=', rel, ' side=', side
        if (record) then
          write (*, '(a,l1)') ' record draft=', ok
        else
          write (*, '(a,l1)') ' check draft=', ok
          if (.not. ok) helmholtz_check = .false.
        end if
      end do
    end do
    flush (6)
    if (.not. helmholtz_check) print '(a)', 'helmholtz-check: FMM3D does not compute the draft''s kernel'
  end function helmholtz_check

  ! The `helmholtz` mode of the header.
  subroutine helmholtz_run()
    character(len=4096) :: hproblem, hprefix, hlist, htoken, harg
    character(len=8) :: hmagic
    integer(8) :: hheader(4), hn, hs, ht, hrepeat, hfull, r, ier, jj, hkind, hm, hpg
    integer(8), allocatable :: sampled(:)
    real(8), allocatable :: sources(:,:), targets(:,:), at(:,:)
    complex(8), allocatable :: charges(:), hpot(:), hgrad(:,:), spot(:), sgrad(:,:)
    complex(8), allocatable :: dipvec(:,:)
    complex(8), allocatable :: tpot(:), tgrad(:,:)
    ! Several vectors or potentials only (Helmholtz CH9.1a2a): FMM3D's (nd, ...) arrays.
    complex(8), allocatable :: vcharges(:,:), vpot(:,:), vgrad(:,:,:), vspot(:,:), vsgrad(:,:,:)
    logical :: vectors
    complex(8) :: zk
    real(8) :: zre, zim, heps, best, ht0, ht1, htree
    integer :: hstart, hcomma, hunit
    logical :: direct
    character(len=256) :: hbind, hplaces

    if (command_argument_count() < 6 .or. command_argument_count() > 9) then
      print '(a)', 'usage: fmm3d_driver helmholtz PROBLEM PREFIX ZK_RE ZK_IM TOKEN[,TOKEN...] [REPEAT [FULL [PG]]]'
      stop 2
    end if
    call get_command_argument(2, hproblem)
    call get_command_argument(3, hprefix)
    call get_command_argument(4, harg)
    read (harg, *) zre
    call get_command_argument(5, harg)
    read (harg, *) zim
    call get_command_argument(6, hlist)
    hrepeat = 1
    if (command_argument_count() >= 7) then
      call get_command_argument(7, harg)
      read (harg, *) hrepeat
    end if
    hfull = 0
    if (command_argument_count() >= 8) then
      call get_command_argument(8, harg)
      read (harg, *) hfull
    end if
    hpg = 2
    if (command_argument_count() == 9) then
      call get_command_argument(9, harg)
      read (harg, *) hpg
    end if
    if (hpg /= 1 .and. hpg /= 2) then
      print '(a)', 'helmholtz: PG is 1 (potentials) or 2 (gradients)'
      stop 2
    end if
    zk = cmplx(zre, zim, kind=8)
    if (.not. helmholtz_check()) stop 1

    open (newunit=hunit, file=hproblem, access='stream', form='unformatted', status='old', &
        action='read')
    read (hunit) hmagic
    if (hmagic /= 'NDFMMHP1' .and. hmagic /= 'NDFMMHD1' .and. hmagic /= 'NDFMMHV1') then
      print '(a)', 'helmholtz: not a Helmholtz problem file: '//trim(hproblem)
      stop 1
    end if
    read (hunit) hheader
    hn = hheader(1)
    hs = hheader(2)
    ht = hheader(3)
    hkind = 0
    hm = 1
    if (hmagic == 'NDFMMHV1') then
      read (hunit) hm
      if (hm < 1 .or. ht /= 0) then
        print '(a)', 'helmholtz: a problem of vectors needs m >= 1 and no targets: '//trim(hproblem)
        stop 1
      end if
    end if
    vectors = hmagic == 'NDFMMHV1' .or. hpg == 1
    if (hmagic == 'NDFMMHD1') then
      read (hunit) hkind
      if ((hkind /= 1 .and. hkind /= 2) .or. ht /= 0) then
        print '(a)', 'helmholtz: a dipole problem needs kind 1 or 2 and no targets: '//trim(hproblem)
        stop 1
      end if
    end if
    allocate (sources(3,hn), charges(hn), sampled(hs), targets(3,max(ht, 1_8)))
    allocate (dipvec(3,hn))
    charges = 0
    dipvec = 0
    if (vectors .and. (hkind /= 0 .or. ht /= 0)) then
      print '(a)', 'helmholtz: dipoles and targets take one vector with gradients: '//trim(hproblem)
      stop 1
    end if
    read (hunit) sources
    if (vectors) allocate (vcharges(hm,hn))
    if (hmagic == 'NDFMMHV1') then
      read (hunit) vcharges
    else if (hkind /= 1) then
      read (hunit) charges
      if (vectors) vcharges(1,:) = charges
    end if
    if (hkind /= 0) read (hunit) dipvec
    read (hunit) sampled
    if (ht > 0) read (hunit) targets(:,1:ht)
    close (hunit)
    if (minval(sampled) < 0 .or. maxval(sampled) >= hn) then
      print '(a)', 'helmholtz: a sampled index is outside the sources'
      stop 1
    end if
    allocate (at(3,hs), hpot(hn), hgrad(3,hn), spot(hs), sgrad(3,hs))
    allocate (tpot(max(ht, 1_8)), tgrad(3,max(ht, 1_8)))
    ! Potentials only (PG = 1) write no gradient: its arrays stay one point long.
    if (vectors) allocate (vpot(hm,hn), vgrad(hm,3,merge(hn, 1_8, hpg == 2)), vspot(hm,hs), &
        vsgrad(hm,3,merge(hs, 1_8, hpg == 2)))
    do jj = 1, hs
      at(:,jj) = sources(:,sampled(jj) + 1)
    end do
    print '(a,i0,a,i0,a,i0,a,i0,a,2es24.16)', 'helmholtz: problem n=', hn, ' sampled=', hs, &
        ' targets=', ht, ' seed=', hheader(4), ' zk=', zk
    if (hkind /= 0) then
      print '(a,i0)', 'helmholtz: dipoles kind=', hkind
      if (.not. helmholtz_dipole_check()) stop 1
    end if
    if (vectors) then
      print '(a,i0,a,i0)', 'helmholtz: problem vectors=', hm, ' pg=', hpg
      if (.not. helmholtz_vec_check()) stop 1
    end if
    call get_environment_variable('OMP_PROC_BIND', hbind)
    call get_environment_variable('OMP_PLACES', hplaces)
    print '(a,i0,a,a,a,a,a,i0)', 'helmholtz: binding proc_bind=', omp_get_proc_bind(), &
        ' OMP_PROC_BIND=', trim(hbind), ' OMP_PLACES=', trim(hplaces), ' threads=', &
        omp_get_max_threads()

    hstart = 1
    do while (hstart <= len_trim(hlist))
      hcomma = index(hlist(hstart:), ',')
      if (hcomma == 0) then
        htoken = hlist(hstart:len_trim(hlist))
        hstart = len_trim(hlist) + 1
      else
        htoken = hlist(hstart:hstart + hcomma - 2)
        hstart = hstart + hcomma
      end if
      direct = htoken == 'direct'
      htree = -1
      if (.not. direct) then
        read (htoken, *) heps
        htree = helmholtz_tree_seconds(heps, sources, hn, targets, ht, hpg)
      end if
      best = huge(1d0)
      do r = 1, hrepeat
        spot = 0
        sgrad = 0
        tpot = 0
        tgrad = 0
        if (vectors) then
          vspot = 0
          if (hpg == 2) vsgrad = 0
        end if
        ht0 = omp_get_wtime()
        if (vectors .and. direct .and. hpg == 2) then
          call h3ddirectcg(hm, zk, sources, vcharges, hn, at, hs, vspot, vsgrad, 1d-300)
        else if (vectors .and. direct) then
          call h3ddirectcp(hm, zk, sources, vcharges, hn, at, hs, vspot, 1d-300)
        else if (vectors .and. hpg == 2) then
          call hfmm3d_s_c_g_vec(hm, heps, zk, hn, sources, vcharges, vpot, vgrad, ier)
          call failed(ier)
        else if (vectors .and. hm == 1) then
          call hfmm3d_s_c_p(heps, zk, hn, sources, vcharges, vpot, ier)
          call failed(ier)
        else if (vectors) then
          call hfmm3d_s_c_p_vec(hm, heps, zk, hn, sources, vcharges, vpot, ier)
          call failed(ier)
        else if (direct .and. hkind == 1) then
          call h3ddirectdg(1_8, zk, sources, dipvec, hn, at, hs, spot, sgrad, 1d-300)
        else if (direct .and. hkind == 2) then
          call h3ddirectcdg(1_8, zk, sources, charges, dipvec, hn, at, hs, spot, sgrad, 1d-300)
        else if (direct) then
          call h3ddirectcg(1_8, zk, sources, charges, hn, at, hs, spot, sgrad, 1d-300)
          if (ht > 0) call h3ddirectcg(1_8, zk, sources, charges, hn, targets, ht, tpot, &
              tgrad, 1d-300)
        else if (hkind == 1) then
          call hfmm3d_s_d_g(heps, zk, hn, sources, dipvec, hpot, hgrad, ier)
          call failed(ier)
        else if (hkind == 2) then
          call hfmm3d_s_cd_g(heps, zk, hn, sources, charges, dipvec, hpot, hgrad, ier)
          call failed(ier)
        else if (ht > 0) then
          call hfmm3d_st_c_g(heps, zk, hn, sources, charges, hpot, hgrad, ht, targets, tpot, &
              tgrad, ier)
          call failed(ier)
        else
          call hfmm3d_s_c_g(heps, zk, hn, sources, charges, hpot, hgrad, ier)
          call failed(ier)
        end if
        ht1 = omp_get_wtime()
        best = min(best, ht1 - ht0)
      end do
      if (vectors .and. .not. direct) then
        do jj = 1, hs
          vspot(:,jj) = vpot(:,sampled(jj) + 1)
          if (hpg == 2) vsgrad(:,:,jj) = vgrad(:,:,sampled(jj) + 1)
        end do
      else if (.not. direct) then
        do jj = 1, hs
          spot(jj) = hpot(sampled(jj) + 1)
          sgrad(:,jj) = hgrad(:,sampled(jj) + 1)
        end do
      end if
      open (newunit=hunit, file=trim(hprefix)//'-'//trim(htoken)//'.out', access='stream', &
          form='unformatted', status='replace', action='write')
      if (vectors) then
        write (hunit) 'NDFMMHO2', hs, ht, hm, hpg, vspot
        if (hpg == 2) write (hunit) vsgrad
      else
        write (hunit) 'NDFMMHO1', hs, ht, spot, sgrad
        if (ht > 0) write (hunit) tpot(1:ht), tgrad(:,1:ht)
      end if
      close (hunit)
      if (hfull == 1 .and. .not. direct) then
        open (newunit=hunit, file=trim(hprefix)//'-'//trim(htoken)//'.full.out', &
            access='stream', form='unformatted', status='replace', action='write')
        if (vectors) then
          write (hunit) 'NDFMMHF2', hn, hm, hpg, vpot
          if (hpg == 2) write (hunit) vgrad
        else
          write (hunit) 'NDFMMHF1', hn, hpot, hgrad
        end if
        close (hunit)
      end if
      if (direct) then
        write (*, '(a,a,a,i0,a,i0,a,es24.16,a,a)') 'helmholtz: token=', trim(htoken), &
            ' threads=', omp_get_max_threads(), ' repeat=', hrepeat, ' seconds=', best, &
            ' out=', trim(hprefix)//'-'//trim(htoken)//'.out'
      else
        write (*, '(a,a,a,i0,a,i0,a,es24.16,a,a,a,es24.16)') 'helmholtz: token=', &
            trim(htoken), ' threads=', omp_get_max_threads(), ' repeat=', hrepeat, &
            ' seconds=', best, ' out=', trim(hprefix)//'-'//trim(htoken)//'.out', ' tree_s=', &
            htree
      end if
      flush (6)
    end do
  end subroutine helmholtz_run

  ! The dipoles' two-point check of the header (Helmholtz CH9.0b2); true when every case matches
  ! §3.15 with d = dipvec.
  logical function helmholtz_dipole_check()
    complex(8) :: zks(6), zk, v(3), d(3,2), pot(2), grad(3,2), e, want(4), got(4)
    real(8) :: x(3,2), rel, other
    integer(8) :: ier
    integer :: c, r
    logical :: ok
    character(len=12) :: routine
    real(8), parameter :: pi = 3.14159265358979323846d0

    zks = [(1d0, 0d0), (2.5d0, 0d0), (1d0, 0.5d0), (2.5d0, 1d0), (0d0, 0.5d0), (0d0, 3d0)]
    x = 0
    x(1,2) = 1
    v = [(0.3d0, -0.7d0), (0.2d0, 0.1d0), (-0.5d0, 0.4d0)]
    d = 0
    d(:,2) = v
    helmholtz_dipole_check = .true.
    do c = 1, size(zks)
      zk = zks(c)
      e = exp((0d0, 1d0) * zk) / (4 * pi)
      want = [-v(1) * (1 - (0d0, 1d0) * zk) * e, v(1) * (zk * zk - 2 + 2 * (0d0, 1d0) * zk) * e, &
          (1 - (0d0, 1d0) * zk) * v(2) * e, (1 - (0d0, 1d0) * zk) * v(3) * e]
      do r = 1, 2
        pot = 0
        grad = 0
        if (r == 1) then
          routine = 'hfmm3d_s_d_g'
          call hfmm3d_s_d_g(1d-12, zk, 2_8, x, d, pot, grad, ier)
          call failed(ier)
        else
          routine = 'h3ddirectdg'
          call h3ddirectdg(1_8, zk, x, d, 2_8, x, 2_8, pot, grad, 1d-300)
        end if
        got = [pot(1), grad(1,1), grad(2,1), grad(3,1)]
        rel = maxval(abs(got - want) / abs(want))
        other = max(abs(pot(2)), maxval(abs(grad(:,2)))) / (abs(e) * maxval(abs(v)))
        ok = rel <= 1d-12 .and. other <= 1d-15
        write (*, '(a,2es24.16,a,a)', advance='no') 'helmholtz-dipole-check: zk=', zk, &
            ' routine=', trim(routine)
        write (*, '(a,2es24.16,a,6es24.16)', advance='no') ' pot1=', pot(1), ' grad1=', &
            grad(:,1)
        write (*, '(a,es10.3,a,es10.3,a,l1)') ' rel=', rel, ' at_x2=', other, ' check=', ok
        if (.not. ok) helmholtz_dipole_check = .false.
      end do
    end do
    flush (6)
    if (.not. helmholtz_dipole_check) print '(a)', &
        'helmholtz-dipole-check: FMM3D''s dipoles are not CONVENTIONS §3.15''s with d = dipvec'
  end function helmholtz_dipole_check

  ! The vectors' and potentials' check of the header (Helmholtz CH9.1a2a); true when FMM3D's
  ! vectorised and potential-only calls give its one-vector, gradients call's values to 1e-12 of
  ! the largest value.
  logical function helmholtz_vec_check()
    integer(8), parameter :: cn = 200, cm = 3
    real(8) :: x(3,cn), state, largest, scale, pscale, r(3 * cn + 2 * cm * cn)
    complex(8) :: zk, q(cm,cn), q1(cn), pv(cm,cn), gv(cm,3,cn), p1(cm,cn), g1(cm,3,cn)
    complex(8) :: pp(cn), ppv(cm,cn)
    integer(8) :: ier, j, d, a
    integer :: c
    character(len=20) :: routine

    ! A fixed sequence for the points in (0,1)^3 and the charges: Park and Miller's minimal
    ! standard generator, its products below 2**46, so exact in real(8).
    state = 1
    do j = 1, size(r)
      state = modulo(state * 16807d0, 2147483647d0)
      r(j) = state / 2147483647d0
    end do
    do j = 1, cn
      x(:,j) = r(3 * j - 2:3 * j)
      do d = 1, cm
        a = 3 * cn + 2 * (cm * (j - 1) + d)
        q(d,j) = cmplx(2 * r(a - 1) - 1, 2 * r(a) - 1, kind=8)
      end do
    end do
    zk = (2.5d0, 0.5d0)
    call hfmm3d_s_c_g_vec(cm, 1d-12, zk, cn, x, q, pv, gv, ier)
    call failed(ier)
    do d = 1, cm
      q1 = q(d,:)
      call hfmm3d_s_c_g(1d-12, zk, cn, x, q1, p1(d,:), g1(d,:,:), ier)
      call failed(ier)
    end do
    q1 = q(1,:)
    call hfmm3d_s_c_p(1d-12, zk, cn, x, q1, pp, ier)
    call failed(ier)
    call hfmm3d_s_c_p_vec(cm, 1d-12, zk, cn, x, q, ppv, ier)
    call failed(ier)
    ! Each comparison over the largest value it compares: φ and ∇φ for the gradients' call, φ alone
    ! for the potentials'.
    pscale = maxval(abs(p1))
    helmholtz_vec_check = .true.
    do c = 1, 3
      select case (c)
      case (1)
        routine = 'hfmm3d_s_c_g_vec'
        scale = max(pscale, maxval(abs(g1)))
        largest = max(maxval(abs(pv - p1)), maxval(abs(gv - g1)))
      case (2)
        routine = 'hfmm3d_s_c_p'
        scale = maxval(abs(p1(1,:)))
        largest = maxval(abs(pp - p1(1,:)))
      case default
        routine = 'hfmm3d_s_c_p_vec'
        scale = pscale
        largest = maxval(abs(ppv - p1))
      end select
      write (*, '(a,a,a,es10.3,a,l1)') 'helmholtz-vec-check: routine=', trim(routine), &
          ' largest=', largest / scale, ' check=', largest <= 1d-12 * scale
      if (largest > 1d-12 * scale) helmholtz_vec_check = .false.
    end do
    flush (6)
    if (.not. helmholtz_vec_check) print '(a)', &
        'helmholtz-vec-check: FMM3D''s vectorised or potential-only calls differ from hfmm3d_s_c_g'
  end function helmholtz_vec_check

  ! Helmholtz CH4.5: FMM3D's setup of one `hfmm3d_s_c_g` (or, with targets, `hfmm3d_st_c_g`)
  ! call at `eps`, timed apart from the call as the Laplace mode times `lfmm3d`'s: the
  ! subdivision rule of the linked build (`hndiv`, the `fastker` build's own), the tree and the
  ! sort of the points into it, as `hfmm3d` calls them (charges, gradients at the sources and
  ! at the targets if any). FMM3D keeps nothing between calls, so every call repeats this.
  function helmholtz_tree_seconds(teps, tsrc, tn, ttarg, tnt, tpg) result(seconds)
    real(8), intent(in) :: teps, tsrc(3,*), ttarg(3,*)
    integer(8), intent(in) :: tn, tnt, tpg
    real(8) :: seconds
    integer(8) :: tndiv, tflag, tlevels, tboxes, tltree, tptr(8), tlmin, tlmax, tunif, tper
    integer(8) :: tpghtarg
    integer(8), allocatable :: titree(:), tisrc(:), tisrcse(:,:), titarg(:), titargse(:,:)
    real(8), allocatable :: tcenters(:,:), tboxsize(:)
    real(8) :: tt0

    tpghtarg = 0
    if (tnt > 0) tpghtarg = 2
    tlmin = 0
    tlmax = 51
    tunif = 0
    tper = 0
    tt0 = omp_get_wtime()
    call hndiv(teps, tn, tnt, 1_8, 0_8, tpg, tpghtarg, tndiv, tflag)
    call pts_tree_mem(tsrc, tn, ttarg, tnt, tflag, tndiv, tlmin, tlmax, tper, tunif, tlevels, &
        tboxes, tltree)
    allocate (titree(tltree), tboxsize(0:tlevels), tcenters(3,tboxes))
    call pts_tree_build(tsrc, tn, ttarg, tnt, tflag, tndiv, tlmin, tlmax, tper, tunif, &
        tlevels, tboxes, tltree, titree, tptr, tcenters, tboxsize)
    allocate (tisrcse(2,tboxes), tisrc(tn), titargse(2,tboxes), titarg(max(tnt, 1_8)))
    call pts_tree_sort(tn, tsrc, titree, tltree, tboxes, tlevels, tptr, tcenters, tisrc, tisrcse)
    call pts_tree_sort(tnt, ttarg, titree, tltree, tboxes, tlevels, tptr, tcenters, titarg, &
        titargse)
    seconds = omp_get_wtime() - tt0
    deallocate (titree, tboxsize, tcenters, tisrcse, tisrc, titargse, titarg)
  end function helmholtz_tree_seconds

end program fmm3d_driver
