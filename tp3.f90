MODULE iteratif
    IMPLICIT NONE
    CONTAINS
    
    ! Calcul de la norme 2 d'un vecteur
    FUNCTION norme2(v) RESULT(res)
    REAL, DIMENSION(:), INTENT(IN) :: v
    REAL :: res
    INTEGER :: i, n
    n = SIZE(v)
    res = 0.0
    DO i = 1, n
        res = res + v(i)**2
    END DO
    res = SQRT(res)
    END FUNCTION norme2
    
    ! Produit matrice-vecteur: res = A.v
    FUNCTION matvec(A, v) RESULT(res)
    REAL, DIMENSION(:,:), INTENT(IN) :: A
    REAL, DIMENSION(:), INTENT(IN) :: v
    REAL, DIMENSION(SIZE(v)) :: res
    INTEGER :: i, j, n
    n = SIZE(v)
    DO i = 1, n
        res(i) = 0.0
        DO j = 1, n
            res(i) = res(i) + A(i,j) * v(j)
        END DO
    END DO
    END FUNCTION matvec
    
    ! Methode de Jacobi
    SUBROUTINE jacobi(A, b, u, eps, kmax, niter, converged)
    REAL, DIMENSION(:,:), INTENT(IN) :: A
    REAL, DIMENSION(:), INTENT(IN) :: b
    REAL, DIMENSION(:), INTENT(INOUT) :: u
    REAL, INTENT(IN) :: eps
    INTEGER, INTENT(IN) :: kmax
    INTEGER, INTENT(OUT) :: niter
    LOGICAL, INTENT(OUT) :: converged
    REAL, DIMENSION(SIZE(b)) :: r, delta_u
    INTEGER :: k, i, j, n
    REAL :: norm_r
    
    n = SIZE(b)
    converged = .FALSE.
    
    PRINT *, 'Methode de Jacobi (M = D)'
    DO k = 0, kmax
        ! Calcul du residu r = b - A.u
        r = b - matvec(A, u)
        norm_r = norme2(r)
        
        IF (MOD(k, 10) == 0 .OR. k < 5) THEN
            PRINT *, 'Iteration ', k, ' : ||r|| = ', norm_r
        END IF
        
        ! Test de convergence
        IF (norm_r < eps) THEN
            converged = .TRUE.
            niter = k
            PRINT *, 'Convergence atteinte a l''iteration ', k
            RETURN
        END IF
        
        ! Resolution de M.delta_u = r avec M = D
        DO i = 1, n
            delta_u(i) = r(i) / A(i,i)
        END DO
        
        ! Mise a jour: u = u + delta_u
        u = u + delta_u
    END DO
    
    niter = kmax
    PRINT *, 'Nombre max d''iterations atteint sans convergence'
    END SUBROUTINE jacobi
    
    ! Methode de Gauss-Seidel
    SUBROUTINE gauss_seidel(A, b, u, eps, kmax, niter, converged)
    REAL, DIMENSION(:,:), INTENT(IN) :: A
    REAL, DIMENSION(:), INTENT(IN) :: b
    REAL, DIMENSION(:), INTENT(INOUT) :: u
    REAL, INTENT(IN) :: eps
    INTEGER, INTENT(IN) :: kmax
    INTEGER, INTENT(OUT) :: niter
    LOGICAL, INTENT(OUT) :: converged
    REAL, DIMENSION(SIZE(b)) :: r, delta_u
    INTEGER :: k, i, j, n
    REAL :: norm_r, s
    
    n = SIZE(b)
    converged = .FALSE.
    
    PRINT *, 'Methode de Gauss-Seidel (M = D - E)'
    DO k = 0, kmax
        ! Calcul du residu r = b - A.u
        r = b - matvec(A, u)
        norm_r = norme2(r)
        
        IF (MOD(k, 10) == 0 .OR. k < 5) THEN
            PRINT *, 'Iteration ', k, ' : ||r|| = ', norm_r
        END IF
        
        ! Test de convergence
        IF (norm_r < eps) THEN
            converged = .TRUE.
            niter = k
            PRINT *, 'Convergence atteinte a l''iteration ', k
            RETURN
        END IF
        
        ! Resolution de M.delta_u = r avec M = D - E (descente)
        DO i = 1, n
            s = 0.0
            DO j = 1, i-1
                s = s + A(i,j) * delta_u(j)
            END DO
            delta_u(i) = (r(i) - s) / A(i,i)
        END DO
        
        ! Mise a jour: u = u + delta_u
        u = u + delta_u
    END DO
    
    niter = kmax
    PRINT *, 'Nombre max d''iterations atteint sans convergence'
    END SUBROUTINE gauss_seidel
    
    ! Methode SOR (Successive Over-Relaxation)
    SUBROUTINE sor(A, b, u, omega, eps, kmax, niter, converged)
    REAL, DIMENSION(:,:), INTENT(IN) :: A
    REAL, DIMENSION(:), INTENT(IN) :: b
    REAL, DIMENSION(:), INTENT(INOUT) :: u
    REAL, INTENT(IN) :: omega, eps
    INTEGER, INTENT(IN) :: kmax
    INTEGER, INTENT(OUT) :: niter
    LOGICAL, INTENT(OUT) :: converged
    REAL, DIMENSION(SIZE(b)) :: r, delta_u
    INTEGER :: k, i, j, n
    REAL :: norm_r, s
    
    n = SIZE(b)
    converged = .FALSE.
    
    PRINT *, 'Methode SOR (M = D/omega - E) avec omega = ', omega
    DO k = 0, kmax
        ! Calcul du residu r = b - A.u
        r = b - matvec(A, u)
        norm_r = norme2(r)
        
        IF (MOD(k, 10) == 0 .OR. k < 5) THEN
            PRINT *, 'Iteration ', k, ' : ||r|| = ', norm_r
        END IF
        
        ! Test de convergence
        IF (norm_r < eps) THEN
            converged = .TRUE.
            niter = k
            PRINT *, 'Convergence atteinte a l''iteration ', k
            RETURN
        END IF
        
        ! Resolution de M.delta_u = r avec M = D/omega - E
        DO i = 1, n
            s = 0.0
            DO j = 1, i-1
                s = s + A(i,j) * delta_u(j)
            END DO
            delta_u(i) = omega * (r(i) - s) / A(i,i)
        END DO
        
        ! Mise a jour: u = u + delta_u
        u = u + delta_u
    END DO
    
    niter = kmax
    PRINT *, 'Nombre max d''iterations atteint sans convergence'
    END SUBROUTINE sor
    
    ! Affichage d'une matrice
    SUBROUTINE affiche(M)
    REAL, DIMENSION(:,:), INTENT(IN) :: M
    INTEGER :: i, j, nl, nc
    nl = SIZE(M,1)
    nc = SIZE(M,2)
    DO i = 1, nl
        WRITE(*, fmt='(30F10.4)') (M(i,j), j=1, nc)
    END DO
    PRINT *
    END SUBROUTINE affiche
    
    ! Affichage d'un vecteur
    SUBROUTINE affiche_vec(x)
    REAL, DIMENSION(:), INTENT(IN) :: x
    INTEGER :: i, n
    n = SIZE(x)
    WRITE(*, fmt='(30F10.4)') (x(i), i=1, n)
    PRINT *
    END SUBROUTINE affiche_vec
    
    END MODULE iteratif
    
    PROGRAM tp3_methodes_iteratives
    USE iteratif
    IMPLICIT NONE
    
    ! Variables pour test TD 3.1
    INTEGER, PARAMETER :: n_test = 4
    REAL, DIMENSION(n_test, n_test) :: A_test
    REAL, DIMENSION(n_test) :: b_test, u_test
    REAL :: eps
    INTEGER :: kmax, niter
    LOGICAL :: converged
    
    ! Variables pour equation de chaleur stationnaire periodique
    INTEGER, PARAMETER :: nx = 100
    REAL, DIMENSION(nx, nx) :: A_chaleur
    REAL, DIMENSION(nx) :: b_chaleur, u_chaleur, xmesh, f_vec
    REAL :: h, pi, omega
    INTEGER :: i, j, funit
    
    pi = 4.0 * ATAN(1.0)
    eps = 1.0E-15
    kmax = 10000
    
    PRINT *, '==========================================================='
    PRINT *, 'TP3 - Methodes iteratives pour systemes lineaires'
    PRINT *, '==========================================================='
    
    !!! PARTIE 1: Test sur exemple TD 3.1
    PRINT *, ''
    PRINT *, '==========================================================='
    PRINT *, 'PARTIE 1: Test sur matrice exemple TD 3.1'
    PRINT *, '==========================================================='
    
    ! Matrice exemple (tridiagonale dominante diagonale)
    A_test = 0.0
    A_test(1,1) = 4.0
    A_test(1,2) = -1.0
    DO i = 2, n_test-1
        A_test(i,i-1) = -1.0
        A_test(i,i) = 4.0
        A_test(i,i+1) = -1.0
    END DO
    A_test(n_test, n_test-1) = -1.0
    A_test(n_test, n_test) = 4.0
    
    b_test = (/1.0, 2.0, 3.0, 4.0/)
    
    PRINT *, 'Matrice A:'
    CALL affiche(A_test)
    PRINT *, 'Second membre b:'
    CALL affiche_vec(b_test)
    
    ! Test Jacobi
    PRINT *, ''
    PRINT *, '-----------------------------------------------------------'
    u_test = 0.0
    CALL jacobi(A_test, b_test, u_test, eps, kmax, niter, converged)
    PRINT *, 'Solution obtenue:'
    CALL affiche_vec(u_test)
    
    ! Test Gauss-Seidel
    PRINT *, ''
    PRINT *, '-----------------------------------------------------------'
    u_test = 0.0
    CALL gauss_seidel(A_test, b_test, u_test, eps, kmax, niter, converged)
    PRINT *, 'Solution obtenue:'
    CALL affiche_vec(u_test)
    
    ! Test SOR avec omega = 1.06
    PRINT *, ''
    PRINT *, '-----------------------------------------------------------'
    u_test = 0.0
    omega = 1.06
    CALL sor(A_test, b_test, u_test, omega, eps, kmax, niter, converged)
    PRINT *, 'Solution obtenue:'
    CALL affiche_vec(u_test)
    
    !!! PARTIE 2: Equation de chaleur stationnaire periodique
    PRINT *, ''
    PRINT *, '==========================================================='
    PRINT *, 'PARTIE 2: Equation de chaleur stationnaire 1D periodique'
    PRINT *, '==========================================================='
    PRINT *, '-d²u/dx² = f(x) = sin(2*pi*x) sur [0,1] periodique'
    PRINT *, 'avec contrainte integrale(u dx) = 0'
    PRINT *, 'nx = ', nx
    
    ! Parametres
    h = 1.0 / REAL(nx)
    
    ! Construction du maillage et du second membre
    DO i = 1, nx
        xmesh(i) = REAL(i) * h
        f_vec(i) = SIN(2.0 * pi * xmesh(i))
    END DO
    
    ! Construction de la matrice A (voir enonce TP3)
    A_chaleur = 0.0
    
    ! Premiere ligne (avec condition integrale)
    A_chaleur(1,1) = 4.0
    A_chaleur(1,2) = 1.0
    A_chaleur(1,nx) = -1.0
    DO j = 2, nx-1
        A_chaleur(1,j) = 2.0
    END DO
    
    ! Lignes 2 a nx-1 (equation discrete standard)
    DO i = 2, nx-1
        A_chaleur(i,i-1) = -1.0
        A_chaleur(i,i) = 2.0
        A_chaleur(i,i+1) = -1.0
    END DO
    
    ! Derniere ligne (avec periodicite: voisin de droite = x1)
    A_chaleur(nx,1) = -1.0
    A_chaleur(nx,nx-1) = -1.0
    A_chaleur(nx,nx) = 2.0
    
    ! Construction du second membre b = h²f
    b_chaleur = h * h * f_vec
    
    PRINT *, ''
    PRINT *, 'Resolution par methode SOR avec omega = 1.06'
    PRINT *, '-----------------------------------------------------------'
    
    ! Resolution par SOR
    u_chaleur = 0.0
    omega = 1.06
    CALL sor(A_chaleur, b_chaleur, u_chaleur, omega, eps, kmax, niter, converged)
    
    ! Sauvegarde de la solution
    OPEN(newunit=funit, file='solution_chaleur_periodique.dat', status='replace')
    WRITE(funit, *) '# x u(x) f(x)'
    DO i = 1, nx
        WRITE(funit, *) xmesh(i), u_chaleur(i), f_vec(i)
    END DO
    CLOSE(funit)
    
    PRINT *, ''
    PRINT *, 'Solution sauvegardee dans: solution_chaleur_periodique.dat'
    PRINT *, ''
    PRINT *, 'Verification de la contrainte integrale:'
    PRINT *, 'Integrale(u dx) = ', SUM(u_chaleur) * h, ' (doit etre ~ 0)'
    PRINT *, ''
    PRINT *, 'Pour tracer avec gnuplot:'
    PRINT *, '  plot "solution_chaleur_periodique.dat" u 1:2 w l title "u(x)", \'
    PRINT *, '       "" u 1:3 w l title "f(x)"'
    PRINT *, ''
    
    !!! PARTIE 3 (optionnelle): Determination de omega optimal
    PRINT *, '==========================================================='
    PRINT *, 'PARTIE 3 (optionnelle): Recherche omega optimal'
    PRINT *, '==========================================================='
    PRINT *, 'Test de differentes valeurs de omega pour SOR'
    PRINT *, 'Matrice du TD 3.2 (a definir selon l''exercice)'
    PRINT *, ''
    PRINT *, 'omega    niter'
    DO i = 1, 19
        omega = 0.1 * REAL(i)
        u_test = 0.0
        CALL sor(A_test, b_test, u_test, omega, eps, kmax, niter, converged)
        PRINT *, omega, '   ', niter
    END DO
    
    END PROGRAM tp3_methodes_iteratives