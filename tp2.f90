MODULE lineaire
    IMPLICIT NONE
    CONTAINS
    
    ! Procedure de factorisation A=LU
    SUBROUTINE decomp(A,L,U)
    REAL, DIMENSION(:,:), INTENT(IN) :: A
    REAL, DIMENSION(:,:), INTENT(OUT) :: L, U
    INTEGER :: i, j, k, n
    REAL :: s
    n = SIZE(A,1)
    L = 0.0
    U = 0.0
    DO j = 1, n
        L(j,j) = 1.0
        DO i = 1, j
            s = 0.0
            DO k = 1, i-1
                s = s + L(i,k)*U(k,j)
            END DO
            U(i,j) = A(i,j) - s
        END DO
        DO i = j+1, n
            s = 0.0
            DO k = 1, j-1
                s = s + L(i,k)*U(k,j)
            END DO
            L(i,j) = (A(i,j) - s) / U(j,j)
        END DO
    END DO
    END SUBROUTINE decomp
    
    ! Procedure de descente (resolution de L.y = b)
    SUBROUTINE descente(L,y,b)
    REAL, DIMENSION(:,:), INTENT(IN) :: L
    REAL, DIMENSION(:), INTENT(IN) :: b
    REAL, DIMENSION(:), INTENT(OUT) :: y
    INTEGER :: i, k, n
    REAL :: s
    n = SIZE(L,1)
    DO i = 1, n
        s = 0.0
        DO k = 1, i-1
            s = s + L(i,k)*y(k)
        END DO
        y(i) = (b(i) - s) / L(i,i)
    END DO
    END SUBROUTINE descente
    
    ! Procedure de remontee (resolution de U.x = y)
    SUBROUTINE remontee(U,x,y)
    REAL, DIMENSION(:,:), INTENT(IN) :: U
    REAL, DIMENSION(:), INTENT(IN) :: y
    REAL, DIMENSION(:), INTENT(OUT) :: x
    INTEGER :: i, k, n
    REAL :: s
    n = SIZE(U,1)
    DO i = n, 1, -1
        s = 0.0
        DO k = i+1, n
            s = s + U(i,k)*x(k)
        END DO
        x(i) = (y(i) - s) / U(i,i)
    END DO
    END SUBROUTINE remontee
    
    ! Resolution de A.x = b avec A = LU
    SUBROUTINE resolution_LU(A, x, b)
    REAL, DIMENSION(:,:), INTENT(IN) :: A
    REAL, DIMENSION(:), INTENT(IN) :: b
    REAL, DIMENSION(:), INTENT(OUT) :: x
    REAL, DIMENSION(SIZE(A,1), SIZE(A,1)) :: L, U
    REAL, DIMENSION(SIZE(b)) :: y
    ! Factorisation LU
    CALL decomp(A, L, U)
    ! Descente: L.y = b
    CALL descente(L, y, b)
    ! Remontee: U.x = y
    CALL remontee(U, x, y)
    END SUBROUTINE resolution_LU
    
    ! Affichage d'une matrice
    SUBROUTINE affiche(M)
    REAL, DIMENSION(:,:), INTENT(IN) :: M
    INTEGER :: i, j, nl, nc
    nl = SIZE(M,1)
    nc = SIZE(M,2)
    DO i = 1, nl
        WRITE(*, fmt='(30E12.4)') (M(i,j), j=1, nc)
    END DO
    PRINT *
    END SUBROUTINE affiche
    
    ! Affichage d'un vecteur
    SUBROUTINE affiche_vec(x)
    REAL, DIMENSION(:), INTENT(IN) :: x
    INTEGER :: i, n
    n = SIZE(x)
    WRITE(*, fmt='(30E12.4)') (x(i), i=1, n)
    PRINT *
    END SUBROUTINE affiche_vec
    
    END MODULE lineaire
    
    PROGRAM tp2_implicite
    USE lineaire
    IMPLICIT NONE
    
    ! Declaration des variables
    INTEGER, PARAMETER :: n = 4, nx = 100
    REAL, DIMENSION(n,n) :: A, L, U
    REAL, DIMENSION(nx,nx) :: E
    REAL, DIMENSION(n) :: b, x, y
    REAL, DIMENSION(nx) :: Un, Unp1, g, si, xmesh
    REAL :: h, deltaT, mu, t, t_final
    INTEGER :: i, nt, it
    REAL, DIMENSION(5) :: tmon, xmon
    INTEGER :: funit
    
    ! Parametres du probleme
    h = 1.0 / REAL(nx)
    mu = 1.0
    deltaT = mu * h * h
    t_final = 2.5
    nt = INT(t_final / deltaT)
    
    PRINT *, '========================================='
    PRINT *, 'TP2 - Schema implicite pour equation de la chaleur'
    PRINT *, '========================================='
    PRINT *, 'Parametres:'
    PRINT *, '  nx = ', nx
    PRINT *, '  h = ', h
    PRINT *, '  mu = ', mu
    PRINT *, '  deltaT = ', deltaT
    PRINT *, '  t_final = ', t_final
    PRINT *, '  nombre de pas de temps = ', nt
    PRINT *, '========================================='
    
    !!! PARTIE 1: Verification des subroutines (Exercice TD 2.1)
    PRINT *, 'PARTIE 1: Test sur matrice 4x4'
    A = RESHAPE((/2.,-1.,0.,0.,-1.,2.,-1.,0.,0.,-1.,2.,-1.,0.,0.,-1.,2./), (/n,n/))
    b = (/1., 0., 0., 0./)
    PRINT *, 'Matrice A:'
    CALL affiche(A)
    PRINT *, 'Second membre b:'
    CALL affiche_vec(b)
    
    ! Factorisation A=LU
    CALL decomp(A, L, U)
    PRINT *, 'Matrice L:'
    CALL affiche(L)
    PRINT *, 'Matrice U:'
    CALL affiche(U)
    
    ! Resolution de LUx=b
    CALL descente(L, y, b)
    PRINT *, 'Vecteur y (apres descente):'
    CALL affiche_vec(y)
    CALL remontee(U, x, y)
    PRINT *, 'Solution x:'
    CALL affiche_vec(x)
    PRINT *, '========================================='
    
    !!! PARTIE 2: Resolution du probleme de chaleur implicite
    PRINT *, 'PARTIE 2: Resolution du probleme de chaleur'
    
    ! Construction de la matrice E et du vecteur si
    E = 0.0
    si = 0.0
    si(1) = mu
    
    E(1,1) = 1.0 + 2.0*mu
    E(1,2) = -mu
    DO i = 2, nx-1
        E(i,i-1) = -mu
        E(i,i) = 1.0 + 2.0*mu
        E(i,i+1) = -mu
    END DO
    E(nx,nx-1) = -2.0*mu
    E(nx,nx) = 1.0 + 2.0*mu
    
    ! Maillage spatial
    DO i = 1, nx
        xmesh(i) = REAL(i) * h
    END DO
    
    ! Condition initiale
    Un = 0.0
    
    ! Instants de monitoring
    tmon = (/0.2, 0.4, 0.6, 0.8, 2.0/)
    xmon = (/0.1, 0.2, 0.25, 0.5, 0.75/)
    
    ! Ouverture des fichiers pour les profils
    OPEN(newunit=funit, file='profils_implicite.dat', status='replace')
    WRITE(funit, *) '# x u(t=0.2) u(t=0.4) u(t=0.6) u(t=0.8) u(t=2.0)'
    
    ! Boucle en temps
    t = 0.0
    DO it = 1, nt
        t = t + deltaT
        
        ! Construction du second membre g = Un + si
        g = Un + si
        
        ! Resolution de E.Unp1 = g
        CALL resolution_LU(E, Unp1, g)
        
        ! Mise a jour
        Un = Unp1
        
        ! Sauvegarde des profils aux instants tmon
        IF (ABS(t - tmon(1)) < deltaT/2.0 .OR. &
            ABS(t - tmon(2)) < deltaT/2.0 .OR. &
            ABS(t - tmon(3)) < deltaT/2.0 .OR. &
            ABS(t - tmon(4)) < deltaT/2.0 .OR. &
            ABS(t - tmon(5)) < deltaT/2.0) THEN
            DO i = 1, nx
                WRITE(funit, *) xmesh(i), Un(i)
            END DO
            WRITE(funit, *)
            WRITE(funit, *)
        END IF
    END DO
    
    CLOSE(funit)
    
    PRINT *, 'Solution finale (quelques points):'
    PRINT *, 'x = 0.1: u = ', Un(INT(0.1/h))
    PRINT *, 'x = 0.5: u = ', Un(INT(0.5/h))
    PRINT *, 'x = 1.0: u = ', Un(nx)
    PRINT *, '========================================='
    PRINT *, 'Fichier genere: profils_implicite.dat'
    PRINT *, 'Pour tracer avec gnuplot:'
    PRINT *, '  plot "profils_implicite.dat" index 0 w l title "t=0.2"'
    
    END PROGRAM tp2_implicite