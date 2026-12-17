!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

PROGRAM compare_sparse
   USE dbm_api, ONLY: dbm_library_init,dbm_library_finalize
   USE cp_dbcsr_api,                    ONLY: dbcsr_finalize_lib,&
                                              dbcsr_init_lib
   USE cp_log_handling,                 ONLY: cp_add_default_logger,&
                                              cp_logger_create,&
                                              cp_logger_release,&
                                              cp_logger_type,&
                                              cp_rm_default_logger
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE localizer_dbcsr_factor,          ONLY: localizer_factor_release,&
                                              localizer_factor_solve,&
                                              localizer_factor_type,&
                                              localizer_factorize
   USE localizer_sparse_inertia,        ONLY: sparse_inertia_count,&
                                              sparse_inertia_finish,&
                                              sparse_inertia_start,&
                                              sparse_inertia_type,&
                                              sparse_metric_solve,&
                                              sparse_metric_start
   USE localizer_sparse_pfaffian, ONLY: sparse_z2_evaluate
   USE machine,                         ONLY: default_output_unit
   USE message_passing,                 ONLY: mp_para_env_type,&
                                              mp_world_finalize,&
                                              mp_world_init
   USE spectral_localizer,              ONLY: localizer_matrix_evaluate,&
                                              localizer_pfaffian_sign
   USE spectral_localizer_sparse,       ONLY: localizer_sparse_evaluate

   IMPLICIT NONE

   TYPE(mp_para_env_type), POINTER :: para_env
   TYPE(cp_logger_type), POINTER :: logger
   COMPLEX(KIND=dp), ALLOCATABLE :: matrix(:, :), metric(:, :), h(:, :)
   COMPLEX(KIND=dp) :: tx(2, 2), ty(2, 2), coordinate
   INTEGER :: length, n, i, j, x, y, io
   REAL(KIND=dp) :: factor
   CHARACTER(LEN=12) :: arg

   ALLOCATE (para_env)
   CALL mp_world_init(para_env)
   io = -1
   IF (para_env%is_source()) io = default_output_unit
   CALL cp_logger_create(logger, para_env=para_env, default_global_unit_nr=io, close_global_unit_on_dealloc=.FALSE.)
   CALL cp_add_default_logger(logger)
   CALL dbm_library_init()
   CALL dbcsr_init_lib(para_env%get_handle(), io)
   CALL get_command_argument(1, arg)
   READ (arg,*) length
   CALL get_command_argument(2, arg)
      n = 2*length**2
      ALLOCATE (h(n, n), metric(n, n), matrix(2*n, 2*n))
      h = 0.0_dp
      metric = 0.0_dp
      matrix = 0.0_dp
      tx = RESHAPE([CMPLX(0.5_dp, 0.0_dp, dp), CMPLX(0.0_dp, -0.5_dp, dp), &
                    CMPLX(0.0_dp, -0.5_dp, dp), CMPLX(-0.5_dp, 0.0_dp, dp)], [2, 2])
      ty = RESHAPE([0.5_dp, 0.5_dp, -0.5_dp, -0.5_dp], [2, 2])
      DO y = 1, length
         DO x = 1, length
            i = 2*((y - 1)*length + x) - 1
            h(i, i) = -1.0_dp
            h(i + 1, i + 1) = 1.0_dp
            metric(i, i) = 1.0_dp
            metric(i + 1, i + 1) = 1.0_dp
            coordinate = 0.25_dp*CMPLX(x - 0.5_dp*(length + 1), -(y - 0.5_dp*(length + 1)), dp)
            matrix(i, n + i) = coordinate
            matrix(i + 1, n + i + 1) = coordinate
            IF (x < length) THEN
               j = i + 2
               h(i:i + 1, j:j + 1) = tx
               h(j:j + 1, i:i + 1) = CONJG(TRANSPOSE(tx))
            END IF
            IF (y < length) THEN
               j = i + 2*length
               h(i:i + 1, j:j + 1) = ty
               h(j:j + 1, i:i + 1) = CONJG(TRANSPOSE(ty))
            END IF
         END DO
      END DO
      matrix(:n, :n) = h
      matrix(n + 1:, n + 1:) = -h
      matrix(n + 1:, :n) = CONJG(TRANSPOSE(matrix(:n, n + 1:)))
      CALL aii_tests(h, matrix, metric)
      DEALLOCATE (h, metric, matrix)
   CALL dbm_library_finalize()
   CALL dbcsr_finalize_lib()
   CALL cp_rm_default_logger()
   CALL cp_logger_release(logger)
   DEALLOCATE (para_env)
   CALL mp_world_finalize()

CONTAINS
   SUBROUTINE compare(matrix, metric, expected, label, aii, expected_gap)
      COMPLEX(KIND=dp), INTENT(IN)                       :: matrix(:, :), metric(:, :)
      INTEGER, INTENT(IN)                                :: expected
      CHARACTER(LEN=*), INTENT(IN)                       :: label
      LOGICAL, INTENT(IN), OPTIONAL                      :: aii
      REAL(dp), INTENT(IN), OPTIONAL                     :: expected_gap

      COMPLEX(KIND=dp)                                   :: av, bv
      INTEGER                                            :: c, col, dense_idx, dense_status, dim, &
                                                            idx, k, order, pass, physical, r, row, &
                                                            status
      INTEGER(int_8)                                     :: fill, memory_limit, peak_memory
      INTEGER(KIND=int_8)                                :: after, before, rate
      INTEGER, ALLOCATABLE                               :: cols(:), rows(:)
      LOGICAL :: use_aii
      INTEGER :: repeat, trial, mode
      REAL(dp) :: gap_seconds, skew_seconds
      INTEGER(int_8) :: start_skew, stop_skew
      REAL(dp)                                           :: residual
      REAL(KIND=dp)                                      :: ar, br, dense_seconds, gap, lower, &
                                                            ratio, sparse_seconds, upper
      REAL(KIND=dp), ALLOCATABLE                         :: a(:), b(:), identity(:)
      TYPE(sparse_inertia_type)                          :: stats

      use_aii = .FALSE.
      IF (PRESENT(aii)) use_aii = aii
      IF (TRIM(arg)=='metric' .AND. label/='AII complex nonorthogonal') RETURN
      IF (TRIM(arg)=='orthogonal' .AND. label/='AII spin-mixed') RETURN
      dim = SIZE(matrix, 1)
      physical = dim/2
      order = 2*dim
      CALL SYSTEM_CLOCK(before, rate)
      IF (para_env%is_source()) THEN
         CALL localizer_matrix_evaluate(matrix, metric, use_aii, 1.e-10_dp, 1.e-10_dp, 1.e-8_dp, &
                                        dense_idx, gap, ratio, dense_status)
      END IF
      CALL para_env%bcast(dense_idx, para_env%source)
      CALL para_env%bcast(gap, para_env%source)
      CALL para_env%bcast(dense_status, para_env%source)
      CALL SYSTEM_CLOCK(after)
      dense_seconds = REAL(after - before, dp)/REAL(rate, dp)
      DO pass = 1, 2
         k = 0
         DO row = 1, order
            IF (MOD(row - 1, para_env%num_pe) /= para_env%mepos) CYCLE
            r = MOD(row - 1, dim) + 1
            DO col = 1, row
               c = MOD(col - 1, dim) + 1
               av = matrix(r, c)
               bv = 0.0_dp
               IF ((r - 1)/physical == (c - 1)/physical) THEN
                  bv = metric(MOD(r - 1, physical) + 1, MOD(c - 1, physical) + 1)
               END IF
               IF ((row - 1)/dim == (col - 1)/dim) THEN
                  ar = REAL(av, dp)
                  br = REAL(bv, dp)
               ELSE
                  ar = AIMAG(av)
                  br = AIMAG(bv)
               END IF
               IF (ar == 0.0_dp .AND. br == 0.0_dp .AND. row /= col) CYCLE
               k = k + 1
               IF (pass == 2) THEN
                  rows(k) = row
                  cols(k) = col
                  a(k) = ar
                  b(k) = br
                  identity(k) = 0.0_dp
                  IF (row == col) identity(k) = 1.0_dp
               END IF
            END DO
         END DO
         IF (pass == 1) ALLOCATE (rows(k), cols(k), a(k), b(k), identity(k))
      END DO
      IF (dense_status /= 0 .OR. dense_idx /= expected) ERROR STOP 'Dense reference failed'
      repeat = 1
      DO trial = 1, repeat
      DO mode = 1, 1
      k = 1
      CALL para_env%sync()
      CALL SYSTEM_CLOCK(before)
      CALL localizer_sparse_evaluate(order, rows, cols, a, b, identity, para_env, 1.e-10_dp, 1.e-8_dp, &
                                     idx, lower, upper, ratio, stats, status)
      CALL para_env%sync()
      CALL SYSTEM_CLOCK(after)
      gap_seconds = REAL(after-before,dp)/REAL(rate,dp)
      skew_seconds = 0.0_dp
      residual = 0.0_dp
      fill = 0
      peak_memory = 0
      IF (use_aii .AND. status == 0) THEN
         IF (idx /= 0) ERROR STOP 'TR pair has a nonzero signature'
         CALL SYSTEM_CLOCK(start_skew)
         CALL sparse_z2_evaluate(order, rows, cols, a, b, para_env, 1.e-10_dp, ratio, lower, &
                                 idx, residual, fill, status, peak_memory_bytes=peak_memory)
         CALL para_env%sync()
         CALL SYSTEM_CLOCK(stop_skew)
         skew_seconds = REAL(stop_skew-start_skew,dp)/REAL(rate,dp)
      END IF
      IF (para_env%is_source()) WRITE(*,'(A,1X,*(G0,1X))') 'PAIR',trial,k,order,status,dense_status,idx,dense_idx,&
          gap,lower,upper,residual,gap_seconds,skew_seconds,stats%factorizations,fill,peak_memory,stats%input_entries,stats%factor_entries,dense_seconds,ratio,TRIM(label)
      IF (para_env%is_source()) FLUSH(default_output_unit)
      IF (status /= dense_status) THEN
         IF (para_env%is_source()) THEN
            WRITE (*, '(A,2I6,3ES16.7,I8)') TRIM(label)//' status(dense,sparse)/metric/gap/count ', &
               dense_status, status, ratio, lower, upper, stats%factorizations
         END IF
         ERROR STOP 'Sparse/dense resolution mismatch'
      END IF
      IF (status == 0) THEN
         IF (idx /= dense_idx .OR. idx /= expected) ERROR STOP 'Sparse/dense index mismatch'
         IF (gap < lower .OR. gap > upper .OR. upper-lower > 1.e-10_dp .OR. residual > 1.e-9_dp) ERROR STOP 'Generalized gap bracket mismatch'
         IF (PRESENT(expected_gap)) THEN
            IF (expected_gap < lower .OR. expected_gap > upper) ERROR STOP 'Analytic gap outside shifted inertia bracket'
         END IF
      END IF
      END DO
      END DO
   END SUBROUTINE compare
! **************************************************************************************************
!> \brief Compare nontrivial spin-mixed AII models and metric congruences with the dense oracle.
!> \param h Scalar QWZ Hamiltonian
!> \param local Scalar QWZ localizer
!> \param s Scalar metric
! **************************************************************************************************
   SUBROUTINE aii_tests(h, local, s)
      COMPLEX(dp), INTENT(IN)                            :: h(:, :), local(:, :), s(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: a(:, :), change(:, :), spin_h(:, :), &
                                                            spin_s(:, :)
      INTEGER                                            :: i, n

      n = SIZE(h, 1)
      ALLOCATE (spin_h(2*n, 2*n), spin_s(2*n, 2*n), a(4*n, 4*n), change(2*n, 2*n))
      spin_h = 0.0_dp
      spin_s = 0.0_dp
      a = 0.0_dp
      spin_h(:n, :n) = h
      spin_h(n + 1:, n + 1:) = CONJG(h)
      spin_s(:n, :n) = s
      spin_s(n + 1:, n + 1:) = s
      DO i = 1, n, 2
         spin_h(i, n + i + 1) = CMPLX(0.1_dp, 0.05_dp, dp)
         spin_h(i + 1, n + i) = -spin_h(i, n + i + 1)
      END DO
      spin_h(n + 1:, :n) = CONJG(TRANSPOSE(spin_h(:n, n + 1:)))
      a(:2*n, :2*n) = spin_h
      a(2*n + 1:, 2*n + 1:) = -spin_h
      a(:n, 2*n + 1:3*n) = local(:n, n + 1:)
      a(n + 1:2*n, 3*n + 1:) = local(:n, n + 1:)
      a(2*n + 1:, :2*n) = CONJG(TRANSPOSE(a(:2*n, 2*n + 1:)))
      CALL compare(a, spin_s, 1, 'AII spin-mixed', .TRUE.)
      IF (TRIM(arg)=='orthogonal') RETURN
      change = 0.0_dp
      DO i = 1, n
         change(i, i) = CMPLX(0.8_dp + 0.02_dp*MOD(i, 5), 0.1_dp, dp)
         IF (i < n) change(i, i + 1) = CMPLX(0.02_dp, -0.01_dp, dp)
      END DO
      change(n + 1:, n + 1:) = CONJG(change(:n, :n))
      spin_s(:, :) = MATMUL(CONJG(TRANSPOSE(change)), MATMUL(spin_s, change))
      a(:2*n, :2*n) = MATMUL(CONJG(TRANSPOSE(change)), MATMUL(a(:2*n, :2*n), change))
      a(2*n + 1:, 2*n + 1:) = -a(:2*n, :2*n)
      a(:2*n, 2*n + 1:) = MATMUL(CONJG(TRANSPOSE(change)), MATMUL(a(:2*n, 2*n + 1:), change))
      a(2*n + 1:, :2*n) = CONJG(TRANSPOSE(a(:2*n, 2*n + 1:)))
      CALL compare(a, spin_s, 1, 'AII complex nonorthogonal', .TRUE.)
   END SUBROUTINE aii_tests
END PROGRAM compare_sparse
