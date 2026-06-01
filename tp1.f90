MODULE mod
IMPLICIT NONE
CONTAINS

! Subroutine pour afficher une matrice
SUBROUTINE affiche(M)
    REAL, DIMENSION(:,:), INTENT(IN) :: M
    INTEGER :: i, j, nl, nc
    nl = SIZE(M,1) ! nombre de lignes
    nc = SIZE(M,2) ! nombre de colonnes
    DO i = 1, nl
        WRITE(*,fmt = '(30E12.4)') (M(i,j), j = 1, nc)
    END DO
    PRINT *
END SUBROUTINE affiche

! Subroutine pour afficher un vecteur
SUBROUTINE affiche_vec(x)
    REAL, DIMENSION(:), INTENT(IN) :: x
    INTEGER :: i, n
    n = SIZE(x)
    WRITE(*,fmt = '(30E12.4)') (x(i), i = 1, n)
    PRINT *
END SUBROUTINE affiche_vec

END MODULE mod

PROGRAM TP1
USE mod
IMPLICIT NONE

! Déclaration des paramètres
INTEGER, PARAMETER :: nx = 100
REAL, PARAMETER :: mu = 0.25
REAL, PARAMETER :: tfinal = 2.5

! Déclaration des variables
INTEGER :: i, n, nmax, k, idx
REAL :: h, deltaT, t
REAL, DIMENSION(5) :: tmon, xmon
INTEGER, DIMENSION(5) :: imon
REAL, DIMENSION(nx) :: se, U, Un
REAL, DIMENSION(nx,nx) :: C
REAL, DIMENSION(5, nx) :: U_at_times
LOGICAL, DIMENSION(5) :: saved

! Fichiers de sortie
INTEGER :: unit_prof = 10, unit_evol = 11
REAL :: x

! Initialisation des paramètres
h = 1.0 / REAL(nx)
deltaT = mu * h * h
nmax = INT(tfinal / deltaT) + 1

! Temps de monitoring
tmon = (/0.2, 0.4, 0.6, 0.8, 2.0/)

! Points spatiaux de monitoring
xmon = (/0.1, 0.2, 0.25, 0.5, 0.75/)
DO k = 1, 5
    imon(k) = NINT(xmon(k) / h)
    IF (imon(k) < 1) imon(k) = 1
    IF (imon(k) > nx) imon(k) = nx
END DO

PRINT *, '========================================='
PRINT *, 'TP1 - Equation de la chaleur 1D'
PRINT *, 'Schema explicite'
PRINT *, '========================================='
PRINT *, 'Parametres:'
PRINT *, '  nx     =', nx
PRINT *, '  h      =', h
PRINT *, '  deltaT =', deltaT
PRINT *, '  mu     =', mu
PRINT *, '  nmax   =', nmax
PRINT *, '  tfinal =', tfinal
PRINT *, '========================================='

! Construction de la matrice C (tridiagonale)
C = 0.0
C(1,1) = 1.0 - 2.0*mu
C(1,2) = mu

DO i = 2, nx-1
    C(i,i-1) = mu
    C(i,i)   = 1.0 - 2.0*mu
    C(i,i+1) = mu
END DO

! Dernière ligne (condition de Neumann : du/dx = 0 en x=1)
C(nx,nx-1) = 2.0*mu
C(nx,nx)   = 1.0 - 2.0*mu

! Vecteur source (condition de Dirichlet : u=1 en x=0)
se = 0.0
se(1) = mu

! Affichage de la matrice C (seulement pour nx petit)
IF (nx <= 10) THEN
    PRINT *, 'Matrice C:'
    CALL affiche(C)
END IF

! Condition initiale : u(x,t=0) = 0
U = 0.0

! Initialisation pour sauvegarde
U_at_times = 0.0
saved = .FALSE.

! Ouverture des fichiers de sortie
OPEN(unit_prof, FILE='profils_u_vs_x.dat', STATUS='REPLACE')
OPEN(unit_evol, FILE='evolution_u_vs_t.dat', STATUS='REPLACE')

! En-têtes
WRITE(unit_prof, '(A)') '# x  u(t=0.2)  u(t=0.4)  u(t=0.6)  u(t=0.8)  u(t=2.0)'
WRITE(unit_evol, '(A)') '# t  u(x=0.1)  u(x=0.2)  u(x=0.25)  u(x=0.5)  u(x=0.75)'

! Boucle de résolution en temps
t = 0.0
DO n = 0, nmax
    
    ! Sauvegarde de l'évolution temporelle aux points de monitoring
    WRITE(unit_evol, '(6E15.6)') t, (U(imon(k)), k=1,5)
    
    ! Vérification si on est à un temps de monitoring
    DO k = 1, 5
        IF (.NOT. saved(k) .AND. ABS(t - tmon(k)) < deltaT/2.0) THEN
            U_at_times(k, :) = U
            saved(k) = .TRUE.
            PRINT *, 'Profil sauvegarde a t =', t, ' (tmon =', tmon(k), ')'
        END IF
    END DO
    
    ! Calcul du pas de temps suivant : U^{n+1} = C*U^n + se
    Un = MATMUL(C, U) + se
    U = Un
    
    ! Mise à jour du temps
    t = t + deltaT
    
    ! Sortie si on a dépassé tfinal
    IF (t > tfinal) EXIT
    
END DO

! Fermeture du fichier d'évolution temporelle
CLOSE(unit_evol)

! Écriture des profils spatiaux aux temps de monitoring
DO i = 1, nx
    x = REAL(i) * h
    WRITE(unit_prof, '(6E15.6)') x, (U_at_times(k,i), k=1,5)
END DO
CLOSE(unit_prof)

! Affichage des résultats à l'écran
PRINT *, '========================================='
PRINT *, 'Profils u(x) aux temps de monitoring:'
PRINT *, '========================================='
DO k = 1, 5
    PRINT *, 'Temps t =', tmon(k)
    PRINT *, 'u(x=0.0) =', 1.0, ' (condition limite)'
    PRINT *, 'u(x=0.1) =', U_at_times(k, imon(1))
    PRINT *, 'u(x=0.5) =', U_at_times(k, NINT(0.5/h))
    PRINT *, 'u(x=1.0) =', U_at_times(k, nx)
    PRINT *, '-----------------------------------------'
END DO

PRINT *, '========================================='
PRINT *, 'Calcul termine avec succes!'
PRINT *, 'Fichiers generes:'
PRINT *, '  - profils_u_vs_x.dat    (u en fonction de x)'
PRINT *, '  - evolution_u_vs_t.dat  (u en fonction de t)'
PRINT *, '========================================='
PRINT *, ''
PRINT *, 'Pour tracer les courbes avec gnuplot:'
PRINT *, '  gnuplot> plot "profils_u_vs_x.dat" u 1:2 w l title "t=0.2"'
PRINT *, '  gnuplot> plot "evolution_u_vs_t.dat" u 1:2 w l title "x=0.1"'
PRINT *, '========================================='

END PROGRAM TP1