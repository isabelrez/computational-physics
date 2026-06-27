PROGRAM P3_24_25
    IMPLICIT NONE
    REAL :: E_max, D_max
    REAL :: e, a
    REAL, PARAMETER :: precisio_biseccio = 1.d-9, precisio_newton = 1.d-11
    REAL, PARAMETER :: Eo = 4.0d0*ATAN(1.0d0) / 6.0d0
    REAL, PARAMETER :: TH = 2526.5d0, time_TH = 235.d0
    INTEGER :: i
    CHARACTER(len=20) :: file_name

    e = 0.995086d0
    a = 189.857d0

    OPEN(UNIT=10, FILE='P3-24-25-fig1.dat')
    CALL Biseccio(e, a, precisio_biseccio, E_max)
    CLOSE(10)
    PRINT*, 'Arrel trobada pel mètode de la bisecció és: E_max = ', E_max

    OPEN(UNIT=20, FILE='P3-24-25-fig2.dat')
    CALL Newton_Raphson(e, Eo, precisio_newton, TH, time_TH)
    CLOSE(20)

CONTAINS

    SUBROUTINE Biseccio(e, a, precisio_biseccio, E_max)
        IMPLICIT NONE
        REAL, INTENT(IN) :: a, precisio_biseccio
        REAL, INTENT(OUT) :: E_max
        REAL :: E_min, E_mid, F_min, F_mid, D_E

        E_min = 0.2d0
        E_max = 0.6d0

        DO
            E_mid = (E_min + E_max) / 2.d0
            F_min = F(E_min, e)
            F_mid = F(E_mid, e)

            D_E = Distancia(E_mid, a, e)

            ! Save results to file for plotting
            WRITE(10,*) E_mid, D_E

            IF (ABS(F_mid) < precisio_biseccio) THEN
                E_max = E_mid
                EXIT
            END IF

            IF (F_min * F_mid < 0.d0) THEN
                E_max = E_mid
            ELSE
                E_min = E_mid
            END IF
        END DO
    END SUBROUTINE Biseccio

    REAL FUNCTION F(E,e)
        IMPLICIT NONE
        REAL, INTENT(IN) :: E, e
        F = SIN(2.d0 * E) * (1.d0 - e) - (COS(E)*(2-e**2) - e) * SIN(E)
    END FUNCTION F

    ! Function to calculate distance D(E) = sqrt(x(E)**2 + y(E)**2)
    REAL FUNCTION Distancia(E, a, e)
        IMPLICIT NONE
        REAL(8), INTENT(IN) :: E, a
        REAL(8) :: x_E, y_E
        x_E = a * (COS(E) - e)
        y_E = a * SQRT(1.d0 - e**2) * SIN(E)
        d = SQRT(x_E**2 + y_E**2)
    END FUNCTION Distancia

    SUBROUTINE Newton_Raphson(e, Eo, precisio_newton, T, TH)
        IMPLICIT NONE
        REAL, INTENT(IN) :: e, Eo, precisio_newton, T, T_H
        REAL :: E, F_val, dF_val, t
        INTEGER :: i

        DO i = 1, 100
            t = i * T_H / 100.d0
            E = E0
            DO
                F_val = E - (2.d0 * 3.141592653589793d0 * t / T) + e * SIN(E)
                dF_val = 1.d0 - e * COS(E)

                IF (ABS(F_val) < precisio_newton) EXIT
                E = E - F_val / dF_val
            END DO

            ! Save results for plotting E(t)
            WRITE(20,*) t, E
        END DO
    END SUBROUTINE Newton_Raphson

END PROGRAM P3_24_25
