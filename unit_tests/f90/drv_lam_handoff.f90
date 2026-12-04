! drv_lam_handoff -- CLI driver for LAM_HANDOFF_MOD (the extracted
! RD_LAMBDA -> full-iteration handoff predicate and stability-count
! step). Runs a fixed battery and prints one NAME=VALUE line per
! check; test_lam_handoff.py parses and asserts on them.
!
! The driver calls the production module routines -- not a copy of
! the intended logic -- so a regression in the gate, the counter,
! or the predicate fails here exactly as it would in OUTGEN.
!
program drv_lam_handoff
  use set_kind_module
  use lam_handoff_mod
  implicit none
!
  integer cnt
  logical proven
  integer i
  logical lam_ok,all_met
  integer npass
  character(len=160) fails
  real(kind=ldp) low
  integer nflat
  logical stall
!
! ---- LAM_FIELD_GATE(has_lagged, held, freeze, raw_immature,
!                     n_mature, rel_stable) -------------------------
!
! No lagged field (stock, plain SOB+LAM_ES=T): held/frozen flags
! alone decide; the lagged-field inputs are unjudged.
  write(*,'(A,L1)') 'G_nolag_clean=', &
    lam_field_gate(.false.,.false.,.false.,.false.,0,1)
  write(*,'(A,L1)') 'G_nolag_held=', &
    lam_field_gate(.false.,.true.,.false.,.false.,0,1)
  write(*,'(A,L1)') 'G_nolag_freeze=', &
    lam_field_gate(.false.,.false.,.true.,.false.,0,1)
  write(*,'(A,L1)') 'G_nolag_rawimm=', &
    lam_field_gate(.false.,.false.,.false.,.true.,0,1)
!
! Lagged-field routes: any term blocks; a mature field clears.
  write(*,'(A,L1)') 'G_lag_held=', &
    lam_field_gate(.true.,.true.,.false.,.false.,5,2)
  write(*,'(A,L1)') 'G_lag_freeze=', &
    lam_field_gate(.true.,.false.,.true.,.false.,5,2)
  write(*,'(A,L1)') 'G_lag_rawimm=', &
    lam_field_gate(.true.,.false.,.false.,.true.,5,2)
  write(*,'(A,L1)') 'G_lag_window0of2=', &
    lam_field_gate(.true.,.false.,.false.,.false.,0,2)
  write(*,'(A,L1)') 'G_lag_window1of2=', &
    lam_field_gate(.true.,.false.,.false.,.false.,1,2)
  write(*,'(A,L1)') 'G_lag_window2of2=', &
    lam_field_gate(.true.,.false.,.false.,.false.,2,2)
  write(*,'(A,L1)') 'G_lag_window0of1=', &
    lam_field_gate(.true.,.false.,.false.,.false.,0,1)
  write(*,'(A,L1)') 'G_lag_window1of1=', &
    lam_field_gate(.true.,.false.,.false.,.false.,1,1)
!
! ---- LAM_STABLE_STEP(force,lum,frozen,field_nrdy,maxch,val_exit,
!                      n_stable,rdlam_acc -> cnt,proven) ------------
!
! Earning run: 5 consecutive quiet calls (maxch=2 < val_exit=5)
! with n_stable=5 -- proven latches only on the fifth.
  cnt=0; proven=.false.
  do i=1,5
    call lam_stable_step(.false.,.false.,.false.,.false., &
      2.0_LDP,5.0_LDP,5,.false.,cnt,proven)
  end do
  write(*,'(A,I0,A,L1)') 'S_earn5=',cnt,' proven=',proven
!
  cnt=0; proven=.false.
  do i=1,4
    call lam_stable_step(.false.,.false.,.false.,.false., &
      2.0_LDP,5.0_LDP,5,.false.,cnt,proven)
  end do
  write(*,'(A,I0,A,L1)') 'S_earn4=',cnt,' proven=',proven
!
! One demand at/above val_exit after 4 earns resets the streak.
  call lam_stable_step(.false.,.false.,.false.,.false., &
    6.0_LDP,5.0_LDP,5,.false.,cnt,proven)
  write(*,'(A,I0,A,L1)') 'S_reset_demand=',cnt,' proven=',proven
!
  cnt=3; proven=.false.
  call lam_stable_step(.true.,.false.,.false.,.false., &
    2.0_LDP,5.0_LDP,5,.false.,cnt,proven)
  write(*,'(A,I0,A,L1)') 'S_reset_force=',cnt,' proven=',proven
!
  cnt=3; proven=.false.
  call lam_stable_step(.false.,.true.,.false.,.false., &
    2.0_LDP,5.0_LDP,5,.false.,cnt,proven)
  write(*,'(A,I0,A,L1)') 'S_reset_lum=',cnt,' proven=',proven
!
! Field-not-ready resets: the fix for the SOB-mom gap -- a quiet
! demand against an immature lagged field cannot earn or keep the
! stability count.
  cnt=3; proven=.false.
  call lam_stable_step(.false.,.false.,.false.,.true., &
    2.0_LDP,5.0_LDP,5,.false.,cnt,proven)
  write(*,'(A,I0,A,L1)') 'S_reset_field=',cnt,' proven=',proven
!
! A proven latch is also revoked by a field-not-ready call.
  cnt=5; proven=.true.
  call lam_stable_step(.false.,.false.,.false.,.true., &
    2.0_LDP,5.0_LDP,5,.false.,cnt,proven)
  write(*,'(A,I0,A,L1)') 'S_unlatch_field=',cnt,' proven=',proven
!
! Freeze-neutral semantics: a frozen call with the field gate clean
! earns nothing but does not reset (the earn arm requires
! .NOT. frozen). In production a frozen call always carries
! field_nrdy=T and resets through that leg instead.
  cnt=3; proven=.false.
  call lam_stable_step(.false.,.false.,.true.,.false., &
    2.0_LDP,5.0_LDP,5,.false.,cnt,proven)
  write(*,'(A,I0,A,L1)') 'S_frozen_neutral=',cnt,' proven=',proven
!
! Resacc-accepted probe pins the count at n_stable while the field
! reports ready.
  cnt=0; proven=.false.
  call lam_stable_step(.false.,.false.,.false.,.false., &
    20.0_LDP,5.0_LDP,5,.true.,cnt,proven)
  write(*,'(A,I0,A,L1)') 'S_pin_clean=',cnt,' proven=',proven
!
! The pin must not fire against a not-ready field (the old latch
! survived a rejection and re-pinned the count on the same call).
  cnt=0; proven=.false.
  call lam_stable_step(.false.,.false.,.false.,.true., &
    20.0_LDP,5.0_LDP,5,.true.,cnt,proven)
  write(*,'(A,I0,A,L1)') 'S_pin_field_blocked=',cnt,' proven=',proven
!
  cnt=0; proven=.false.
  call lam_stable_step(.true.,.false.,.false.,.false., &
    20.0_LDP,5.0_LDP,5,.true.,cnt,proven)
  write(*,'(A,I0,A,L1)') 'S_pin_force_blocked=',cnt,' proven=',proven
!
  cnt=0; proven=.false.
  call lam_stable_step(.false.,.true.,.false.,.false., &
    20.0_LDP,5.0_LDP,5,.true.,cnt,proven)
  write(*,'(A,I0,A,L1)') 'S_pin_lum_blocked=',cnt,' proven=',proven
!
! ---- LAM_HANDOFF_OK(do_lam_auto,rd_lam,maxch,jfnk_unconv,
!                     nonmono,stable_ok,field_nrdy) -----------------
!
! Stock path (nonmono=F): MAXCH_CTRL < 50 alone decides; stable_ok
! and field_nrdy are not consulted.
  write(*,'(A,L1)') 'H_stock_clean=', &
    lam_handoff_ok(.true.,.true.,49.9_LDP,.false.,.false., &
                   .false.,.false.)
  write(*,'(A,L1)') 'H_stock_at50=', &
    lam_handoff_ok(.true.,.true.,50.0_LDP,.false.,.false., &
                   .true.,.false.)
  write(*,'(A,L1)') 'H_stock_jfnk=', &
    lam_handoff_ok(.true.,.true.,10.0_LDP,.true.,.false., &
                   .true.,.false.)
  write(*,'(A,L1)') 'H_stock_ignores=', &
    lam_handoff_ok(.true.,.true.,10.0_LDP,.false.,.false., &
                   .false.,.true.)
  write(*,'(A,L1)') 'H_stock_nordlam=', &
    lam_handoff_ok(.true.,.false.,10.0_LDP,.false.,.false., &
                   .true.,.false.)
  write(*,'(A,L1)') 'H_stock_noauto=', &
    lam_handoff_ok(.false.,.true.,10.0_LDP,.false.,.false., &
                   .true.,.false.)
!
! Non-monotonic path: stable_ok AND field ready are both required
! on top of the stock terms.
  write(*,'(A,L1)') 'H_nm_clean=', &
    lam_handoff_ok(.true.,.true.,20.0_LDP,.false.,.true., &
                   .true.,.false.)
  write(*,'(A,L1)') 'H_nm_unstable=', &
    lam_handoff_ok(.true.,.true.,20.0_LDP,.false.,.true., &
                   .false.,.false.)
  write(*,'(A,L1)') 'H_nm_field_nrdy=', &
    lam_handoff_ok(.true.,.true.,20.0_LDP,.false.,.true., &
                   .true.,.true.)
  write(*,'(A,L1)') 'H_nm_at50=', &
    lam_handoff_ok(.true.,.true.,50.0_LDP,.false.,.true., &
                   .true.,.false.)
  write(*,'(A,L1)') 'H_nm_jfnk=', &
    lam_handoff_ok(.true.,.true.,20.0_LDP,.true.,.true., &
                   .true.,.false.)
  write(*,'(A,L1)') 'H_nm_quiet_dem=', &
    lam_handoff_ok(.true.,.true.,1.0_LDP,.false.,.true., &
                   .true.,.false.)
!
! ---- strict/weak field split (24-Nov-2026, KN_LAM_PARTIAL_HANDOFF) --
! LAM_HANDOFF_OK reads the weak flag (LAM_FIELD_NOT_READY);
! CONV_EXIT_EVAL reads the strict one (LAM_FIELD_NOT_CONVERGED).
! P1: fold-only hold -- weak F, strict T: the handoff opens, the
!     converged exit stays shut on the all-ray-FULL fold.
! P2: gate hold -- weak T, strict T: both stay shut.
! P3: clean -- both F: both open.
!
  write(*,'(A,L1)') 'P1_partial_handoff=', &
    lam_handoff_ok(.true.,.true.,20.0_LDP,.false.,.true., &
                   .true.,.false.)
  call conv_exit_eval(.false.,.false.,0,1, &
    .false.,0.5_LDP,1.0_LDP,.true.,.false.,.false.,.false., &
    -1,.false.,.true.,0,lam_ok,all_met,npass,fails)
  write(*,'(A,L1,A,A)') 'P1_partial_exit=',all_met, &
    ' fails=',trim(fails)
!
  write(*,'(A,L1)') 'P2_gate_handoff=', &
    lam_handoff_ok(.true.,.true.,20.0_LDP,.false.,.true., &
                   .true.,.true.)
  call conv_exit_eval(.false.,.false.,0,1, &
    .false.,0.5_LDP,1.0_LDP,.true.,.false.,.false.,.false., &
    -1,.true.,.true.,0,lam_ok,all_met,npass,fails)
  write(*,'(A,L1,A,A)') 'P2_gate_exit=',all_met, &
    ' fails=',trim(fails)
!
  write(*,'(A,L1)') 'P3_clean_handoff=', &
    lam_handoff_ok(.true.,.true.,20.0_LDP,.false.,.true., &
                   .true.,.false.)
  call conv_exit_eval(.false.,.false.,0,1, &
    .false.,0.5_LDP,1.0_LDP,.true.,.false.,.false.,.false., &
    -1,.false.,.false.,0,lam_ok,all_met,npass,fails)
  write(*,'(A,L1,A,A)') 'P3_clean_exit=',all_met, &
    ' fails=',trim(fails)
!
! ---- LAM_STALL_STEP(maxch,val_exit,n_stall -> low,nflat,stall) -----
! 04-Dec-2026 [LAM_STALL_N]: the warmup-stall tracker. LOW is the
! running demand low water, N_FLAT the calls since the last new low,
! STALL the per-call verdict (flat count earned AND low water still
! above the exit gate).
!
! Contracting run: every call sets a new low -- the flat count stays
! 0 and the verdict never fires.
  low=huge(1.0_LDP); nflat=0; stall=.false.
  do i=1,10
    call lam_stall_step(300.0_LDP-10.0_LDP*i,5.0_LDP,4,low,nflat,stall)
  end do
  write(*,'(A,I0,A,L1)') 'T_contract=',nflat,' stall=',stall
!
! Floored plateau: demand pinned above the gate earns the verdict
! exactly at n_stall flat calls, not before. (The first call sets
! the low water, so N calls leave N_FLAT=N-1.)
  low=huge(1.0_LDP); nflat=0; stall=.false.
  do i=1,3
    call lam_stall_step(300.0_LDP,5.0_LDP,4,low,nflat,stall)
  end do
  write(*,'(A,I0,A,L1)') 'T_flat3=',nflat,' stall=',stall
  call lam_stall_step(300.0_LDP,5.0_LDP,4,low,nflat,stall)
  write(*,'(A,I0,A,L1)') 'T_flat4=',nflat,' stall=',stall
  call lam_stall_step(300.0_LDP,5.0_LDP,4,low,nflat,stall)
  write(*,'(A,I0,A,L1)') 'T_flat5=',nflat,' stall=',stall
!
! Below-gate floor: flat demand parked under the exit gate is not a
! stall -- the stable count can still earn the handoff.
  low=huge(1.0_LDP); nflat=0; stall=.false.
  do i=1,8
    call lam_stall_step(2.0_LDP,5.0_LDP,4,low,nflat,stall)
  end do
  write(*,'(A,I0,A,L1)') 'T_floor_low=',nflat,' stall=',stall
!
! A new low clears the verdict; the flat count must re-earn.
  low=huge(1.0_LDP); nflat=0; stall=.false.
  do i=1,4
    call lam_stall_step(300.0_LDP,5.0_LDP,4,low,nflat,stall)
  end do
  call lam_stall_step(250.0_LDP,5.0_LDP,4,low,nflat,stall)
  write(*,'(A,I0,A,L1)') 'T_newlow=',nflat,' stall=',stall
!
! n_stall=0 leaves the tracker disarmed (the stock path is
! bit-identical -- the routine is never even called).
  low=huge(1.0_LDP); nflat=0; stall=.false.
  do i=1,8
    call lam_stall_step(300.0_LDP,5.0_LDP,0,low,nflat,stall)
  end do
  write(*,'(A,I0,A,L1)') 'T_disarmed=',nflat,' stall=',stall
!
! V8M15i shape: descend, then a flat spell (oscillation above the
! low) earns the verdict; one shallow new low clears it. This is
! the bounded-grind signature the key exists to name.
  low=huge(1.0_LDP); nflat=0; stall=.false.
  do i=1,10
    call lam_stall_step(900.0_LDP-20.0_LDP*i,5.0_LDP,4,low,nflat,stall)
  end do
  do i=1,4
    call lam_stall_step(700.0_LDP+20.0_LDP*i,5.0_LDP,4,low,nflat,stall)
  end do
  write(*,'(A,I0,A,L1)') 'T_limitcycle=',nflat,' stall=',stall
  call lam_stall_step(650.0_LDP,5.0_LDP,4,low,nflat,stall)
  write(*,'(A,I0,A,L1)') 'T_cyclelow=',nflat,' stall=',stall
!
  write(*,'(A)') 'DONE'
end program drv_lam_handoff
