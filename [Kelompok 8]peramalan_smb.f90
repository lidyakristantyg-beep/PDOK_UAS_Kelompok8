! =====================================================================
!  PROGRAM PERAMALAN GELOMBANG METODE SVERDRUP-MUNK-BRETSCHNEIDER (SMB)
!  Kelompok 8 : 
!  Lidya Kristanty Gultom (12925009)
!  Aline Dwi Qorina N. F. (12925043)
!  Nayla Putri Aprilia A. (12925067)
! =====================================================================
program peramalan_gelombang_smb
    implicit none

    ! Deklarasi Variabel ( Kelompok kind dan konstanta )
    integer,  parameter :: dp = selected_real_kind(15, 307) !dp = double precision
    real(dp), parameter :: g  = 9.81_dp                 ! gravitasi (m/s^2)
    real(dp), parameter :: pi = 3.14159265358979_dp
    integer,  parameter :: n_fetch = 15                 ! jumlah garis fetch
    real(dp), parameter :: fetch_maks = 200000.0_dp     ! batas fetch efektif (m)
    real(dp), parameter :: batas_fds  = 7.15e4_dp       ! batas gt/UA untuk FDS

    ! Variabel fetch efektif
    real(dp) :: xi(n_fetch), alfa(n_fetch), cos_a(n_fetch)
    real(dp) :: sum_xcos, sum_cos, feff

    ! Variabel angin 
    real(dp) :: u_z, z_ukur                 ! kecepatan & tinggi pengukuran
    real(dp) :: durasi_jam, t               ! durasi angin (jam dan detik)
    real(dp) :: t_koreksi                   ! durasi untuk koreksi (maks 36000 s)
    real(dp) :: u10, uf, t1mill, c1, u3600, c2, ut
    real(dp) :: ts, ta, dtas, rt, ui
    real(dp) :: rl, uw, ua
    integer  :: sumber, ada_suhu

    !  Variabel peramalan 
    real(dp) :: x_fetch, gt_ua, tc, fmin, f_pakai
    real(dp) :: hm0, tm, l0, d
    real(dp) :: bd, bt
    character(len=30) :: kondisi, jenis, perairan
    character(len=12) :: t_feff, t_u10, t_t1mill, t_u3600, t_ut, t_dtas
    character(len=12) :: t_rt, t_rl, t_uw, t_ua, t_tc, t_fmin, t_hm0, t_tm
    integer :: i
	integer :: pilihan !pilih fetch sudah efektif atau harus dihitung terlebih dahulu
	character(len=200) :: nama_file

    print *, '=============================================='
    print *, '   PERAMALAN GELOMBANG METODE SMB '
    print *, '=============================================='

    ! (1) Menentukan fetch efektif secara langsung, input 15 baris atau pakai file .dat
	print *, ' '
    print *, '--- 1. FETCH EFEKTIF ---'
    write(*, '(A)', advance='no') ' Pilih input (1 = Feff langsung, 2 = 15 garis fetch, 3 = .dat ERA5): '
    read(*,*) pilihan

    if (pilihan == 1 .or. pilihan == 3) then
        write(*, '(A)', advance='no') ' Fetch efektif Feff (m) : '
        read(*,*) feff
    else
        print *, 'Masukkan panjang 15 garis fetch (m)'
        print *, 'urut dari sudut -42 sampai +42 (interval 6 derajat).'

		sum_xcos = 0.0_dp
		sum_cos  = 0.0_dp
		do i = 1, n_fetch
			alfa(i)  = -42.0_dp + 6.0_dp * real(i - 1, dp)   ! sudut ke-i (derajat)
			cos_a(i) = cos(alfa(i) * pi / 180.0_dp)          ! cos(ai)
			write(*, '(A,F6.1,A)', advance='no') ' Xi sudut ', alfa(i), ' deg (m): '
			read(*,*) xi(i)
			sum_xcos = sum_xcos + xi(i) * cos_a(i)           ! jumlah Xi.cos(ai)
			sum_cos  = sum_cos  + cos_a(i)                   ! jumlah cos(ai)
		end do

		feff = sum_xcos / sum_cos
	end if

    ! Jika fetch efektif > 200 km, gunakan 200 km
    if (feff > fetch_maks) then
        feff = fetch_maks
        print *, 'Catatan: Feff > 200 km, dipakai 200 km.'
    end if

    ! (2) Baca data angin ( manual atau subroutine bacaERA5())
    print *, ' '
    print *, '--- 2. DATA ANGIN ---'
    if (pilihan == 3) then
        write(*, '(A)', advance='no') ' Nama file DAT : '
        read(*,'(A)') nama_file
        call bacaERA5(nama_file, u_z)
        z_ukur = 10.0_dp
    else
        write(*, '(A)', advance='no') ' Kecepatan angin terukur U(z) (m/s)      : '
        read(*,*) u_z
        write(*, '(A)', advance='no') ' Tinggi pengukuran z (m) [ERA5 = 10]     : '
        read(*,*) z_ukur
    end if

	! (3) Input durasi, sumber data, suhu, dan kedalaman
    write(*, '(A)', advance='no') ' Durasi angin bertiup (jam)              : '
    read(*,*) durasi_jam

    if (pilihan == 3) then	 !sumber data
        sumber = 1
    else
        write(*, '(A)', advance='no') ' Sumber data (1 = laut/ERA5, 2 = darat)  : '
        read(*,*) sumber
    end if

    write(*, '(A)', advance='no') ' Suhu udara & air diketahui? (1=ya,0=tdk): '
    read(*,*) ada_suhu
    if (ada_suhu == 1) then
        write(*, '(A)', advance='no') ' Suhu air permukaan Ts (C)               : '
        read(*,*) ts
        write(*, '(A)', advance='no') ' Suhu udara Ta (C)                       : '
        read(*,*) ta
    end if
    write(*, '(A)', advance='no') ' Kedalaman perairan d (m)                : '
    read(*,*) d

    t = durasi_jam * 3600.0_dp          ! durasi aktual (detik)

    ! (4) Koreksi ketinggian angin "U10 = U(z) * (10/z)^(1/7)"
	! -----------------------------------------------------------------
    u10 = u_z * (10.0_dp / z_ukur)**(1.0_dp / 7.0_dp)

    ! (5) Koreksi kecepatan rata-rata angin selama 1 jam menggunakan FUNCTION faktor_c()
    ! -----------------------------------------------------------------
    uf     = u10
    t1mill = 1609.0_dp / uf
    c1     = faktor_c(t1mill)            ! c untuk t1mill
    u3600  = uf / c1                     ! kecepatan rata-rata 1 jam

    t_koreksi = min(t, 36000.0_dp)       ! rumus c hanya berlaku s.d. 36000 s
    c2 = faktor_c(t_koreksi)             ! c untuk durasi aktual
    ut = c2 * u3600                      ! kecepatan terkoreksi durasi

    ! (6) Koreksi stabilitas
    !     RT   = polinomial Resio & Vincent; jika suhu tidak diketahui RT=1.1    ! -----------------------------------------------------------------
    ! -----------------------------------------------------------------
	if (ada_suhu == 1) then
        dtas = ta - ts	!(selisih suhu udara-laut, sumbu grafik CERC)
        dtas = max(-20.0_dp, min(20.0_dp, dtas))   ! polinomial valid -20..20
        rt = 3.1746032e-11_dp * dtas**8 + 4.8253968e-10_dp * dtas**7 &
           - 2.3555556e-8_dp  * dtas**6 - 4.3555556e-7_dp  * dtas**5 &
           + 5.1944444e-6_dp  * dtas**4 + 0.00014144444_dp * dtas**3 &
           - 0.00031563492_dp * dtas**2 - 0.028271429_dp   * dtas + 1.0_dp
    else
        dtas = 0.0_dp
        rt   = 1.1_dp
    end if
    ui = rt * ut

    ! (7) Koreksi pengaruh setempat
    !     Hanya untuk data stasiun darat. Data laut (ERA5) RL = 1.
    !     Syarat: RL = 1.2 jika fetch < 16 km
    !             RL = 0.9 jika UL > 18.5 m/s
    !             RL = 1.13 jika UL < 18.5 m/s
    ! -----------------------------------------------------------------
    if (sumber == 2) then
        if (feff < 16000.0_dp) then
            rl = 1.2_dp
        else if (ui > 18.5_dp) then
            rl = 0.9_dp
        else
            rl = 1.13_dp
        end if
    else
        rl = 1.0_dp
    end if
    uw = rl * ui

    ! (8) Faktor tegangan angin UA 
    !     UA = 0.71 * U^1.23
    ! -----------------------------------------------------------------
    ua = 0.71_dp * uw**1.23_dp

    ! (9) menentukan kondisi FDS/NFDS dan tc
    ! -----------------------------------------------------------------
    x_fetch = g * feff / ua**2           ! parameter tak berdimensi g.F/UA^2

    ! (10) Hitung Hm0 dan Tm perairan dalam
	! * Syarat pertumbuhan gelombang (Pers. II.18)
    !     gt/UA > 7.15e4  -> Fully Developed Sea (FDS)
    !     gt/UA <= 7.15e4 -> Non-Fully Developed Sea (NFDS)
	! * Nilai tc (Pers. II.19) dan penentuan jenis pembatas
    !     FDS  : tc = 0
    !     NFDS : tc = 68.8 (gF/UA^2)^(2/3) (UA/g)
    !            t >= tc -> fetch limited, t < tc -> duration limited
    ! -----------------------------------------------------------------
    gt_ua = g * t / ua

    fmin = 0.0_dp
    if (gt_ua > batas_fds) then
        kondisi = 'Fully Developed Sea'
        tc      = 0.0_dp
        jenis   = '-'
    else
        kondisi = 'Non-Fully Developed Sea'
        tc = 68.8_dp * x_fetch**(2.0_dp / 3.0_dp) * (ua / g)
        if (t >= tc) then
            jenis = 'Fetch limited'
        else
            jenis = 'Duration limited'
        end if
    end if

    ! -----------------------------------------------------------------
    !  Hm0 dan Tm perairan dalam (3 klasifikasi)
    ! -----------------------------------------------------------------
    if (gt_ua > batas_fds) then
        ! (1) Fully developed sea (Pers. II.20 - II.21)
        hm0     = 0.2433_dp * ua**2 / g
        tm      = 8.134_dp * ua / g
        f_pakai = feff

    else if (t >= tc) then
        ! (2) NFDS fetch limited (Pers. II.22 - II.23)
        hm0 = 0.0016_dp * (ua**2 / g) * x_fetch**0.5_dp
        tm  = 0.2857_dp * (ua / g) * x_fetch**(1.0_dp / 3.0_dp)
        f_pakai = feff

    else
        ! (3) NFDS duration limited (Pers. II.24 - II.26)
        !     Fmin = (g t / (68.8 UA))^(3/2) * (UA^2/g)
        !     Catatan: Fmin menggantikan F pada Hm0 dan Tm
        fmin = (g * t / (68.8_dp * ua))**1.5_dp * (ua**2 / g)
        hm0  = 0.0016_dp * (ua**2 / g) * (g * fmin / ua**2)**0.5_dp
        tm   = 0.2857_dp * (ua / g) * (g * fmin / ua**2)**(1.0_dp / 3.0_dp)
        f_pakai = fmin
    end if

    ! Panjang gelombang laut dalam (untuk klasifikasi kedalaman)
    l0 = g * tm**2 / (2.0_dp * pi)

    ! (11) Perairan dangkal 
    !     Dianggap dangkal jika d < L0/2 dan kondisi bukan FDS
    !     (asumsi modul: FDS = perairan dalam)
    ! -----------------------------------------------------------------
    perairan = 'Perairan dalam'
    if (gt_ua <= batas_fds .and. d < l0 / 2.0_dp) then
        perairan = 'Perairan dangkal'
        bd = 0.530_dp * (g * d / ua**2)**0.75_dp
        bt = 0.833_dp * (g * d / ua**2)**0.375_dp

        hm0 = 0.283_dp * (ua**2 / g) * tanh(bd) * &
              tanh(0.00565_dp * (g * f_pakai / ua**2)**0.5_dp / tanh(bd))

        tm  = 7.54_dp * (ua / g) * tanh(bt) * &
              tanh(0.0379_dp * (g * f_pakai / ua**2)**(1.0_dp / 3.0_dp) / tanh(bt))
    end if

    ! (12) OUTPUT HASIL
	! * Ubah angka ke teks dengan SUBROUTINE ke_teks()
    call ke_teks(feff,   2, t_feff)
    call ke_teks(u10,    4, t_u10)
    call ke_teks(t1mill, 4, t_t1mill)
    call ke_teks(u3600,  4, t_u3600)
    call ke_teks(ut,     4, t_ut)
    call ke_teks(dtas,   4, t_dtas)
    call ke_teks(rt,     4, t_rt)
    call ke_teks(rl,     4, t_rl)
    call ke_teks(uw,     4, t_uw)
    call ke_teks(ua,     4, t_ua)
    call ke_teks(tc,     2, t_tc)
    call ke_teks(fmin,   2, t_fmin)
    call ke_teks(hm0,    4, t_hm0)
    call ke_teks(tm,     4, t_tm)

    print *, ' '
    print *, '=============== HASIL PERHITUNGAN ==============='
    write(*,'(3A)') ' Fetch efektif Feff             : ', t_feff,   ' m'
    write(*,'(3A)') ' U10 (koreksi ketinggian)       : ', t_u10,    ' m/s'
    write(*,'(3A)') ' t 1 mil                        : ', t_t1mill, ' s'
    write(*,'(3A)') ' U3600 (rata-rata 1 jam)        : ', t_u3600,  ' m/s'
    write(*,'(3A)') ' Ut (koreksi durasi)            : ', t_ut,     ' m/s'
    write(*,'(3A)') ' Delta T udara-laut             : ', t_dtas,   ' derajat C'
    write(*,'(3A)') ' RT (koreksi stabilitas)        : ', t_rt,     ' '
    write(*,'(3A)') ' RL (koreksi setempat)          : ', t_rl,     ' '
    write(*,'(3A)') ' U terkoreksi akhir             : ', t_uw,     ' m/s'
    write(*,'(3A)') ' UA (faktor tegangan angin)     : ', t_ua,     ' m/s'
    print *, '-------------------------------------------------'
    write(*,'(A,ES12.4,A)') ' g.t/UA                         : ', gt_ua, ' '
    write(*,'(2A)')         ' Kondisi pertumbuhan            : ', trim(kondisi)
    write(*,'(3A)')         ' tc                             : ', t_tc, ' s'
    write(*,'(2A)')         ' Pembatas pertumbuhan           : ', trim(jenis)
    if (fmin > 0.0_dp) write(*,'(3A)') &
                            ' Fmin                           : ', t_fmin, ' m'
    write(*,'(2A)')         ' Jenis perairan                 : ', trim(perairan)
    print *, '-------------------------------------------------'
    write(*,'(3A)') ' Tinggi gelombang signifikan Hm0: ', t_hm0, ' m'
    write(*,'(3A)') ' Periode gelombang Tm           : ', t_tm,  ' s'
    print *, '================================================='

	!Menyimpan hasil
	CALL simpanHasil('hasil_smb.dat', durasi_jam, d, gt_ua, kondisi, jenis, perairan, &
                     t_feff, t_u10, t_ua, t_tc, t_hm0, t_tm)
    print *, 'Hasil disimpan ke hasil_smb.dat'
contains
	! ===================== SUBROUTINE DAN FUNCTION =====================

    ! FUNCTION : faktor c untuk koreksi kecepatan angin terhadap waktu
    function faktor_c(waktu) result(c)
        real(dp), intent(in) :: waktu
        real(dp) :: c
        if (waktu < 3600.0_dp) then
            c = 1.277_dp + 0.296_dp * tanh(0.9_dp * log10(45.0_dp / waktu))
        else
            c = -0.15_dp * log10(waktu) + 1.5334_dp
        end if
    end function faktor_c

    ! SUBROUTINE : pemformat angka untuk mengubah x menjadi teks dengan nd angka
    !	desimal dan SELALU menyertakan nol di depan (0.1389, bukan .1389)
    subroutine ke_teks(x, nd, s)
        real(dp), intent(in) :: x
        integer,  intent(in) :: nd
        character(len=12), intent(out) :: s
        character(len=40) :: tmp

        ! Format dibuat tetap (tanpa format dinamis) 
        select case (nd)
        case (2)
            write(tmp, '(F30.2)') x
        case default
            write(tmp, '(F30.4)') x
        end select

        tmp = adjustl(tmp)
        if (tmp(1:1) == '.') then
            tmp = '0' // trim(tmp)           ! .1389  -> 0.1389
        else if (tmp(1:2) == '-.') then
            tmp = '-0' // trim(tmp(2:))      ! -.5    -> -0.5
        end if
        s = trim(tmp)
        s = adjustr(s)                       ! rata kanan agar sejajar
    end subroutine ke_teks

	!SUBROUTINE : membaca file data
	SUBROUTINE bacaERA5(namaFile, umaks)
		IMPLICIT NONE
		CHARACTER*(*) :: namaFile
		DOUBLE PRECISION :: umaks, u, v, kec, arah
		INTEGER :: n, k, th, bl, hr, jam

		umaks = 0.0D0
		arah  = 0.0D0
		OPEN(UNIT=10, FILE=namaFile, STATUS='OLD')
		READ(10,*) n
		DO k = 1, n
			READ(10,*) th, bl, hr, jam, u, v
			kec = SQRT(u*u + v*v)
			IF (kec .GT. umaks) THEN
				umaks = kec
				arah = ATAN2(-u, -v) * 180.0D0 / 3.14159265358979D0
				IF (arah .LT. 0.0D0) arah = arah + 360.0D0
			ENDIF
		ENDDO
		CLOSE(10)

		WRITE(*,'(A,I6)')   '  Jumlah data        : ', n
		WRITE(*,'(A,F8.3)') '  Angin maks (m/s)   : ', umaks
		WRITE(*,'(A,F6.1)') '  Arah datang (der.) : ', arah
		RETURN
	END SUBROUTINE bacaERA5

end program peramalan_gelombang_smb

! EXTERNAL SUBROUTINE : menyimpan hasil peramalan ke file .dat
SUBROUTINE simpanHasil(namaFile, durasi, d, gtUA, kondisi, jenis, perairan, &
                       tFeff, tU10, tUA, tTc, tHm0, tTm)
    IMPLICIT NONE
    CHARACTER*(*) :: namaFile, kondisi, jenis, perairan
    CHARACTER*(*) :: tFeff, tU10, tUA, tTc, tHm0, tTm
    DOUBLE PRECISION :: durasi, d, gtUA

    OPEN(UNIT=20, FILE=namaFile, STATUS='UNKNOWN')
    WRITE(20,'(A)') '# HASIL PERAMALAN GELOMBANG METODE SMB'
    WRITE(20,'(A,A,A)')     'Fetch efektif Feff     : ', tFeff, ' m'
    WRITE(20,'(A,F12.2,A)') 'Durasi angin           : ', durasi, ' jam'
    WRITE(20,'(A,F12.2,A)') 'Kedalaman perairan     : ', d, ' m'
    WRITE(20,'(A,A,A)')     'U10                    : ', tU10, ' m/s'
    WRITE(20,'(A,A,A)')     'UA                     : ', tUA, ' m/s'
    WRITE(20,'(A,ES12.4)')  'g.t/UA                 : ', gtUA
    WRITE(20,'(A,A)')       'Kondisi pertumbuhan    : ', TRIM(kondisi)
    WRITE(20,'(A,A,A)')     'tc                     : ', tTc, ' s'
    WRITE(20,'(A,A)')       'Pembatas pertumbuhan   : ', TRIM(jenis)
    WRITE(20,'(A,A)')       'Jenis perairan         : ', TRIM(perairan)
    WRITE(20,'(A,A,A)')     'Hm0                    : ', tHm0, ' m'
    WRITE(20,'(A,A,A)')     'Tm                     : ', tTm, ' s'
    CLOSE(20)
    RETURN
END SUBROUTINE simpanHasil
