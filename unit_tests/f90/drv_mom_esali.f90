! Driver for the WP-A ES-ALI premise on MOM_J_CMF_NONMONO_V1.
!
! The manufactured slab is optically thick, coherent-scattering
! dominated, and expanding everywhere.  It isolates the local
! scattering algebra from the compressing-branch refresh defect:
! COH=ESEC/CHI is uniform and the advective diagonal is large enough
! that DGTSV solves the production row in one call.
!
! Modes:
!   seed <tag> <albedo> <seedscale> [writedump]
!       One production solve.  Before it, JNU is filled with
!       seedscale times a rough local-source estimate.  Dumps the
!       model-grid output and the production ALO diagonal.
!   oab  <tag> <albedo>
!       One production solve, then the comp_j_blank OAB recursion is
!       replayed in the driver from the production GET_MOM_ALO_DIAG
!       diagonal.  Per-pass lines print DEN_RAW, DEN, multiplier
!       M=1-1/DEN, the error ratio against the fixed solve, and the
!       theoretical ratio |M|^n.
!
! The production solver object is linked, not copied; all row data
! and the ALO diagonal come from MOD_MOM_J_NONMONO_V1 after the call.

program drv_mom_esali
    use set_kind_module
    use mod_mom_j_nonmono_v1
    use mod_ray_mom_store
    use control_variable_mod, only: conv_diag_lvl
    implicit none

    integer, parameter :: ndp=24, ncfp=4
    real(kind=ldp) :: r(ndp),v(ndp),sig(ndp),sigt(ndp)
    real(kind=ldp) :: chi(ndp),eta(ndp),esec(ndp),vdop(ndp)
    real(kind=ldp) :: jnu(ndp),rsqh(ndp),djdchi(ndp),djdeta(ndp)
    real(kind=ldp) :: frq(ncfp)
    real(kind=ldp) :: freq,dln,vdop_frac,dbb,ic,ibstab
    real(kind=ldp) :: fj,hf,gf,alb,s0,seedscale,t1,t2,nu_nxt
    real(kind=ldp) :: rold(ndp),jsol(ndp),xj(ndp),e0(ndp),den,denraw,mult
    real(kind=ldp) :: rhsimp,resmax,relmax,ratio,theory
    integer :: i,l,it,ios,npass,ndenfloor,ncohgt,ndrawle
    logical :: cohr,alo_ok,wdump
    character(len=32) :: mode,tag,carg
    character(len=6) :: ntyp6,meth,hchk6
    character(len=12) :: inbm6

    mode=' '
    tag='esali'
    call getarg(1,mode)
    call getarg(2,tag)
    if(len_trim(tag) .eq. 0)tag='esali'

    alb=0.99_ldp
    call getarg(3,carg)
    if(len_trim(carg) .gt. 0)read(carg,*)alb

    seedscale=1.0e-8_ldp
    call getarg(4,carg)
    if(len_trim(carg) .gt. 0)read(carg,*)seedscale

    wdump=.false.
    call getarg(5,carg)
    if(len_trim(carg) .gt. 0)wdump=(trim(carg) .eq. '1')

    ! Log-spaced radius, homologous expansion (sigma_true=0).  The
    ! expanding branch is deliberate: this fixture tests scattering
    ! implicitness, not the compressing upwind graph.
    do i=1,ndp
        r(i)=4.0_ldp*(1.0_ldp/4.0_ldp)**(dble(i-1)/dble(ndp-1))
    end do
    v(1)=4.0e3_ldp
    sigt=0.0_ldp
    sig=0.0_ldp
    do i=1,ndp-1
        v(i+1)=v(i)*r(i+1)/r(i)
    end do

    ! Thick thermal source plus a uniform coherent-scattering
    ! fraction.  CHI is total opacity and ESEC the coherent piece,
    ! matching the production calling convention.
    s0=1.0e-4_ldp
    do i=1,ndp
        chi(i)=2.0e2_ldp*(r(1)/r(i))**1.5_ldp
        eta(i)=chi(i)*s0
        esec(i)=alb*chi(i)
        vdop(i)=50.0_ldp
    end do

    frq(1)=1.0e15_ldp
    dln=5.0e-2_ldp
    do l=2,ncfp
        frq(l)=frq(l-1)*exp(-dln)
    end do

    ! Eddington closure store, seeded once.  ND_STORE=ND makes the
    ! production interpolation the identity on this grid.
    fj=1.0_ldp/3.0_ldp
    hf=0.30_ldp
    gf=0.5_ldp
    nd_store=ndp
    allocate(r_store(ndp),rmid_store(ndp),ext_rmid_store(ndp+2), &
        jnu_store(ndp),hnu_store(ndp),nnu_store(ndp),knu_store(ndp), &
        gam_rel_store(ndp),stat=ios)
    if(ios .ne. 0)then
        write(*,'(A)')'RESULT allocation_failed'
        goto 999
    end if
    r_store=r
    do i=1,ndp-1
        rmid_store(i)=0.5_ldp*(r(i)+r(i+1))
    end do
    rmid_store(ndp)=0.9_ldp*r(ndp)
    do i=1,ndp
        jnu_store(i)=s0*(r(1)/r(i))**1.2_ldp
        knu_store(i)=fj*jnu_store(i)
    end do
    do i=1,ndp
        t1=0.5_ldp*(jnu_store(max(1,i-1))+jnu_store(min(ndp,i)))
        hnu_store(i)=hf*t1
        nnu_store(i)=gf*hnu_store(i)
    end do
    gam_rel_store=0.0_ldp
    ext_rmid_store(1)=r(1)+0.1_ldp
    ext_rmid_store(2:ndp+1)=rmid_store(1:ndp)
    ext_rmid_store(ndp+2)=0.8_ldp*r(ndp)
    hn_def_on_nodes=.false.
    hnu_at_ob=hnu_store(1)
    nnu_at_ob=nnu_store(1)
    hnu_at_ib=hf*jnu_store(ndp)
    nnu_at_ib=gf*hnu_at_ib
    hbc=hnu_at_ob/jnu_store(1)
    nbc=nnu_at_ob/jnu_store(1)
    in_hbc=0.4_ldp
    jplus_ib=jnu_store(ndp)*0.9_ldp
    jmin_ib=jnu_store(ndp)*0.1_ldp

    mom_freq_match=.false.
    conv_diag_lvl=0
    ntyp6='N_ON_J'
    inbm6='DIFFUSION'
    hchk6='NONE'
    meth='LOGMON'
    cohr=.true.
    vdop_frac=1.0_ldp
    dbb=1.0e-3_ldp
    ic=2.0e-4_ldp
    ibstab=0.5_ldp

    freq=frq(1)
    nu_nxt=frq(2)
    call set_mom_nu_next(nu_nxt)

    if(mode .eq. 'seed')then
        do i=1,ndp
            jnu(i)=seedscale*eta(i)/max(chi(i),1.0e-290_ldp)
        end do
        call mom_j_cmf_nonmono_v1(eta,chi,esec,v,sig,sigt,r, &
            jnu,rsqh,vdop,vdop_frac,freq,dln,inbm6,dbb,ic,ibstab, &
            ntyp6,hchk6,meth,cohr,1,.true.,.true.,0,1,ndp,1,ncfp)
        call get_mom_alo_diag(djdchi,djdeta,ndp,alo_ok)

        open(unit=301,file=trim(tag)//'_seed.txt',status='replace')
        write(301,'(A)')'# I R CHI ETA ESEC COH JNU DJDETA DJDCHI'
        do i=1,ndp
            write(301,'(I6,8ES25.16)')i,r(i),chi(i),eta(i),esec(i), &
                esec(i)/chi(i),jnu(i),djdeta(i),djdchi(i)
        end do
        close(301)

        if(wdump)then
            open(unit=302,file=trim(tag)//'_nm.txt',status='replace')
            write(302,'(A)')'# I R_NM CHI ETA ESEC COH TA TB TC DTAUONQ PSI XM RSQJ'
            do i=1,nd_nm
                write(302,'(I6,12ES25.16)')i,r_nm(i),chi_nm(i),eta_nm(i), &
                    esec_nm(i),coh_vec_nm(i),ta_nm(i),tb_nm(i),tc_nm(i), &
                    dtauonq_nm(i),psi_nm(i),xm_save_nm(i),rsqjnu_nm(i)
            end do
            close(302)
        end if

        write(*,'(A,L2)')'ALO_OK=',alo_ok
        write(*,'(A,ES16.8E3)')'JMIN=',minval(jnu)
        write(*,'(A,ES16.8E3)')'JMAX=',maxval(jnu)
        write(*,'(A)')'RESULT_OK'
    else if(mode .eq. 'oab')then
        jnu=0.0_ldp
        call mom_j_cmf_nonmono_v1(eta,chi,esec,v,sig,sigt,r, &
            jnu,rsqh,vdop,vdop_frac,freq,dln,inbm6,dbb,ic,ibstab, &
            ntyp6,hchk6,meth,cohr,1,.true.,.true.,0,1,ndp,1,ncfp)
        call get_mom_alo_diag(djdchi,djdeta,ndp,alo_ok)
        jsol=jnu

        open(unit=303,file=trim(tag)//'_oab.txt',status='replace')
        write(303,'(A)')'# PASS I COH DJDETA_XS DENRAW DEN MULT E_ABS THEORY'
        ndenfloor=0
        ncohgt=0
        ndrawle=0
        resmax=0.0_ldp
        relmax=0.0_ldp
        do i=1,ndp
            if(esec(i)/chi(i) .gt. 0.5_ldp)ncohgt=ncohgt+1
            denraw=1.0_ldp-djdeta(i)*esec(i)
            if(denraw .le. 0.01_ldp)ndrawle=ndrawle+1
            den=max(denraw,0.01_ldp)
            if(den .le. 0.0100000001_ldp)ndenfloor=ndenfloor+1
            rold(i)=-0.5_ldp*jsol(i)
            e0(i)=abs(jsol(i)-rold(i))
            xj(i)=rold(i)

            ! Emissivity residual of the returned field written in
            ! implicit-ES form: chi_s*J + eta - chi*S.  At the local
            ! fixed point this is zero; the full row residual is
            ! checked separately in Python from TA/TB/TC/XM.
            rhsimp=esec(i)*jnu(i)+eta(i)-chi(i)*(eta(i)/chi(i))
            resmax=max(resmax,abs(rhsimp))
            relmax=max(relmax,abs(rhsimp)/max(esec(i)*jnu(i),1.0e-290_ldp))
        end do

        npass=6
        do it=1,npass
            do i=1,ndp
                denraw=1.0_ldp-djdeta(i)*esec(i)
                den=max(denraw,0.01_ldp)
                mult=1.0_ldp-1.0_ldp/den
                xj(i)=xj(i)+(jsol(i)-xj(i))/den
                ratio=abs(xj(i)-jsol(i))/max(e0(i),1.0e-290_ldp)
                theory=abs(mult)**it
                if(i .eq. 2 .or. i .eq. ndp/2 .or. i .eq. ndp-1)then
                    write(303,'(I4,I6,7ES16.8)')it,i,esec(i)/chi(i), &
                        djdeta(i)*esec(i),denraw,den,mult,ratio,theory
                end if
            end do
        end do
        close(303)

        open(unit=304,file=trim(tag)//'_den.txt',status='replace')
        write(304,'(A)')'# I COH DJDETA_XS DENRAW DEN'
        do i=1,ndp
            denraw=1.0_ldp-djdeta(i)*esec(i)
            write(304,'(I6,5ES25.16)')i,esec(i)/chi(i), &
                djdeta(i)*esec(i),denraw,max(denraw,0.01_ldp)
        end do
        close(304)

        write(*,'(A,L2)')'ALO_OK=',alo_ok
        write(*,'(A,I8)')'NCOH_GT_HALF=',ncohgt
        write(*,'(A,I8)')'NDENRAW_LE_FLOOR=',ndrawle
        write(*,'(A,I8)')'NDEN_AT_FLOOR=',ndenfloor
        write(*,'(A,ES16.8E3)')'ES_RESMAX=',resmax
        write(*,'(A,ES16.8E3)')'ES_RELMAX=',relmax
        write(*,'(A,ES16.8E3)')'JMIN=',minval(jsol)
        write(*,'(A,ES16.8E3)')'JMAX=',maxval(jsol)
        write(*,'(A)')'RESULT_OK'
    else
        write(*,'(A)')'RESULT unknown_mode'
    end if

999 continue
end program drv_mom_esali
