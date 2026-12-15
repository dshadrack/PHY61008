
program NBody
!Start Program
!Version 2
!Variable Declaration
Implicit none
!Define Variables
doubleprecision :: r(0:6,0:2,0:2),v(0:6,0:2,-6:2),a(0:6,0:2,-6:2), ai(0:6,0:2,0:1), vi(0:6,0:2,0:1),pcu, munit,runit,tunit,vunit
doubleprecision :: G, M(0:6),s(0:6,0:6), d(0:6,0:6,0:2), AU, E0,E1,Vabs_Squared(0:6),COM(0:2),Mtot,Cov(0:2), Aerr, Verr
doubleprecision :: P(0:6), Theta(1:6), pi, Msol, TimeFactor, CurrentTime,Step, year, Small, relerr,length,PCerror,start,finish
Integer(8) :: i,j,k,t,done, n, Logging, counter, frac,systime, nreject
!Per-particle timestep variables
doubleprecision :: rp(0:6,0:2), vp(0:6,0:2), rc(0:6,0:2), err(0:6), TickSize, x, h
Integer(8) :: hstep(0:6), tcur(0:6), pcount(0:6), tblock, Tend, LogInterval, NextLog, IndivSteps, nforce, MaxStep
Logical :: active(0:6), reject(0:6), Finishing, Synced
!Assign constant values
Do
n = 7
t = 0
year = 3600.*24.*365.25
AU = 1.496e11
G = 1*6.67408e-11
pi = 4.*atan(1.)
counter = 0
nreject = 0
Small = 1.0e-10
relerr = 5.0d-12
frac = 0
!
!pcu=3.086d18
!munit = 1.99e33
!runit = AU
!tunit=SQRT((runit*pcu**3)/(G*munit*Msol))/year
!vunit=runit*pcu/(tunit*year*1.d5)
!write(6,*) 'tunit/yrs', tunit
!write(6,*) 'vunit/km/s', vunit

!Randomise Starting angles in xy
Call init_random_seed()
Call random_number(Theta)
Theta = Theta * 2 * pi
Msol = 1.99e30
Timefactor = 1.
!Indexing of Planets In the following order: Sun, Earth, Jupiter, Mars, Saturn, Uranus, Neptune
CurrentTime = 0.
!Masses of bodies
M(0) = 1.*Msol
M(1) = 1.*5.97e24
M(2) = 1.*1.898e27
M(3) = 1.*6.4171e23
M(4) = 5.683e26
M(5) = 8.681e25
M(6) = 1.*1.024e26

v = 0.
!Starting Velocities
v(0,0,0) = 0.
v(0,1,0) = 0.
v(0,2,0) = 0.
v(1,0,0) = 29780. * -1. * cos(Theta(1))
v(1,1,0) = 29780. * -1. * sin(Theta(1))
v(1,2,0) = 0.
v(2,0,0) = 13060. * -1. *cos(Theta(2))
v(2,1,0) = 13060. * -1. *sin(Theta(2))
v(2,2,0) = 0.
v(3,0,0) = 24070. * -1. *cos(Theta(3))
v(3,1,0) = 24070. * -1. *sin(Theta(3))
v(3,2,0) = 0.
v(4,0,0) = 9680. * -1. *cos(Theta(4))
v(4,1,0) = 9680. * -1. *sin(Theta(4))
v(4,2,0) = 0.
v(5,0,0) = 6800. * -1. *cos(Theta(5))
v(5,1,0) = 6800. * -1. *sin(Theta(5))
v(5,2,0) = 0.
v(6,0,0) = 5430. * -1. *cos(Theta(6))
v(6,1,0) = 5430. * -1. *sin(Theta(6))
v(6,2,0) = 0.

!Starting positions
r = 0.
r(0,0,0) = 0.
r(0,1,0) = 0.
r(0,2,0) = 0.
r(1,0,0) = AU * sin(Theta(1)) * -1.
r(1,1,0) = AU * cos(Theta(1))
r(1,2,0) = 0.
r(2,0,0) = 5.2*AU * sin(Theta(2)) * -1.
r(2,1,0) = 5.2*AU * cos(Theta(2))
r(2,2,0) = 0.
r(3,0,0) = 1.52*AU * sin(Theta(3)) * -1.
r(3,1,0) = 1.52*AU * cos(Theta(3))
r(3,2,0) = 0.
r(4,0,0) = 9.583*AU * sin(Theta(4)) * -1.
r(4,1,0) = 9.583*AU * cos(Theta(4))
r(4,2,0) = 0.
r(5,0,0) = 19.201*AU * sin(Theta(5)) * -1.
r(5,1,0) = 19.201*AU * cos(Theta(5))
r(5,2,0) = 0.
r(6,0,0) = 30.07 * AU * sin(Theta(6)) * -1.
r(6,1,0) = 30.07 * AU * cos(Theta(6))
r(6,2,0) = 0.

!Ask for length of time sim should run for
Write(6,*) ("Enter Sim Duration (Years)")
Read *, length



!Empty Arrays
a = 0.
s = 0.
d = 0.
P = 0.
Vabs_Squared = 0.
COM = 0.
Mtot = 0.
Cov = 0.





!Calculate centre of mass / centre of velocity information
Do i = 0,n-1
        Do k = 0,2
                COM(k) = COM(k) + r(i,k,0)*M(i)
                Cov(k) = Cov(k) + v(i,k,0)*M(i)
        End Do
Mtot = Mtot + M(i)
End Do

!Correct for COM and COV
Do i = 0,n-1
    r(i,:,0) = r(i,:,0) - COM/Mtot
    v(i,:,0) = v(i,:,0) - Cov/Mtot
    Do k = 0,2
        Vabs_Squared(i) = Vabs_Squared(i) + v(i,k,0)**2
    End Do
End Do

!Calculate Initial Conditions
    Do i = 0,n-1
            !For each body
            Do j = 0,n-1
                !For each other body
                If (i /= j) then
                !Ignore self
                    !Calculate separation from vectors
                    s(i,j) = ((r(i,0,0)-r(j,0,0))**2 + (r(i,1,0) -r(j,1,0))**2 + (r(i,2,0) - r(j,2,0))**2)**0.5
                    !Running total GPE
                    P(i) = P(i) - G*M(i)*M(j)/s(i,j)
                    !Find vectors i -> j
                    d(i,j,:) = r(j,:,0) - r(i,:,0)
                    !Calculate forces in dimension k, add to force vector array
                    a(i,:,0) = a(i,:,0) + (G*M(j)/(s(i,j))**2)*d(i,j,:)/s(i,j)
                End If
            End Do
    End Do
P = P/2.


Write(6,*) ""

!Report initial energy of system
write(6,*) "Initial Energy of System (J):"
E0 = 0
Do i = 0,n-1
    E0 = E0 + 0.5*M(i)*Vabs_Squared(i) + P(i)
End Do
Write(6,*) E0
!Small timestep while bootstrapping
Step = 1
!Bootstrap into ABM using 2nd order taylor expansion
Do k = 0,3
    !Find new r pos after time-step
    r(:,:,1) = r(:,:,0) + v(:,:,0)*step + 0.5*a(:,:,0)*step**2

    !Reset arrays for current loop
    s = 0.
    d = 0.
    a(:,:,1) = 0.

    !Accleration calculation loop
    Do i = 0,n-1
        !For each other body
        Do j = 0,n-1
            If (i /= j) then
                !Find absolute distance between bodies i and j
                s(i,j) = ((r(i,0,1)-r(j,0,1))**2 + (r(i,1,1) -r(j,1,1))**2 + (r(i,2,1) - r(j,2,1))**2)**0.5
                !For each dimension xyz
                !Find vectors i -> j
                d(i,j,:) = r(j,:,1) - r(i,:,1)
                !Calculate field strength in dimension, add to acceleration vector array
                a(i,:,1) = a(i,:,1) + (G*M(j)/(s(i,j))**2)*d(i,j,:)/s(i,j)
            End if
        End Do
    End Do

    !Update velocity using newfound acceleration
    v(:,:,1) = v(:,:,0) + 0.5*(a(:,:,0) + a(:,:,1))*Step

    !Shift all datapoints backwards in time one step
    a(:,:,-6:0) = a(:,:,-5:1)
    v(:,:,-6:0) = v(:,:,-5:1)
    !Advance positions too, so r stays in step with the v and a histories
    r(:,:,0) = r(:,:,1)
    !Keep track of time elapsed
    t = t+1
    CurrentTime = CurrentTime + Step
End Do
!Bootstrap leaves 5 equally spaced history points (-4..0), one more than
!straight after a timestep change
counter = 1

!Ask for user defined parameters

Write(6,*) ""
Write(6,*) "Log Data to Files? (Type 1 for yes, 0 for no)"
read *, Logging
Write(6,*) ""
Write(6,*) "Use per-particle timesteps? (Type 1 for yes, 0 for one shared timestep)"
read *, IndivSteps
Write(6,*) ""
!Per-particle steps only predict (never correct) the bodies that are not due,
!so they need a tighter tolerance for the same accuracy as one shared step.
!100x tighter gives about the same energy error in about a third of the force
!evaluations
If (IndivSteps == 1) then
    relerr = relerr * 0.01d0
    Write(6,*) "Per-particle timesteps: tolerance tightened to", relerr
    Write(6,*) ""
End If

!Open Log Files
If (Logging == 1) then
    open(2,file = 'Sun Motion.csv')
    open(3,file = 'Earth Motion.csv')
    open(4,file = 'Jupiter Motion.csv')
    open(7,file = 'Mars Motion.csv')
    open(8,file = 'Saturn Motion.csv')
    open(9,file = 'Uranus Motion.csv')
    open(10,file = 'Neptune Motion.csv')
End IF

!Timestep bookkeeping, per particle. Times are held as whole numbers of ticks
!(TickSize seconds) and every step is a power of two ticks, so particles on
!different step levels land on exactly the same block times
TickSize = 1./256.
MaxStep = 2_8**40
hstep = nint(Step/TickSize, 8)
tcur = nint(CurrentTime/TickSize, 8)
pcount = counter
Tend = nint(length*year/TickSize, 8)
LogInterval = max(Tend/2000, 1_8)
NextLog = tcur(0)
nforce = 0
err = 0.
Finishing = .false.

!Begin Simulation
systime = Time()
Call cpu_time(start)
Do
    !The next block time is the earliest time at which any particle is due;
    !only the particles due then (the active ones) are advanced
    tblock = minval(tcur + hstep)
    active = ((tcur + hstep) == tblock)

    !Predict every particle to the block time from its own history. For an
    !active particle this is the usual ABM predictor (one full step); an
    !inactive one is only part way through its step, so its position is
    !predicted for that fraction of a step
    Do i = 0,n-1
        x = dble(tblock - tcur(i)) / dble(hstep(i))
        h = hstep(i) * TickSize
        rp(i,:) = r(i,:,0) + h * ABpoly(x, v(i,:,-3:0))
        vp(i,:) = v(i,:,0) + h * ABpoly(x, a(i,:,-3:0))
    End Do

    !Predicted accelerations of the active particles, then the ABM corrector
    rc = rp
    Do i = 0,n-1
        If (active(i)) then
            h = hstep(i) * TickSize
            r(i,:,1) = rp(i,:)
            v(i,:,1) = vp(i,:)
            Call accel(i, rp, a(i,:,1))
            r(i,:,2) = r(i,:,0) + (h/24.) * ( v(i,:,-2) - 5.* v(i,:,-1) + 19.*v(i,:,0) + 9.* v(i,:,1) )
            v(i,:,2) = v(i,:,0) + (h/24.) * ( a(i,:,-2) - 5.* a(i,:,-1) + 19.*a(i,:,0) + 9.* a(i,:,1) )
            rc(i,:) = r(i,:,2)
        End If
    End Do

    !Corrected accelerations: corrected positions for the active particles,
    !predicted positions for the rest
    Do i = 0,n-1
        If (active(i)) Call accel(i, rc, a(i,:,2))
    End Do

    !Predictor-corrector error of each active particle, measured with vector
    !magnitudes (a component passing through zero would otherwise make the
    !relative error blow up)
    err = 0.
    Do i = 0,n-1
        If (active(i)) then
            PCerror = sqrt(sum((r(i,:,2) - r(i,:,1))**2)) / (sqrt(sum(r(i,:,2)**2)) + Small)
            Verr = sqrt(sum((v(i,:,2) - v(i,:,1))**2)) / (sqrt(sum(v(i,:,2)**2)) + Small)
            Aerr = sqrt(sum((a(i,:,2) - a(i,:,1))**2)) / (sqrt(sum(a(i,:,2)**2)) + Small)
            err(i) = (19./270.) * max(PCerror, Verr, Aerr)
        End If
    End Do

    !Reject the block if any active particle's error is too big: halve the step
    !of the particles at fault (or of every particle, with one shared step) and
    !redo the block. Halving interpolates from 5 equally spaced history points
    !(-4..0); straight after a step change only 4 exist, and each accepted step
    !since then (counted by pcount) adds one more
    reject = .false.
    If (IndivSteps == 1) then
        reject = active .and. (err > relerr) .and. (pcount >= 1) .and. (hstep > 1)
    Else If (any(err > relerr) .and. (pcount(0) >= 1) .and. (hstep(0) > 1)) then
        reject = .true.
    End If
    If (any(reject)) then
        Do i = 0,n-1
            If (reject(i)) then
                Call HalveHistory(i)
                hstep(i) = hstep(i) / 2
                pcount(i) = 0
            End If
        End Do
        nreject = nreject + 1
        Cycle
    End If

    !Block accepted: shift each active particle's history one step backwards
    Do i = 0,n-1
        If (active(i)) then
            v(i,:,-6:0) = v(i,:,-5:1)
            a(i,:,-6:0) = a(i,:,-5:1)
            r(i,:,0) = r(i,:,2)
            v(i,:,0) = v(i,:,2)
            a(i,:,0) = a(i,:,2)
            tcur(i) = tblock
            pcount(i) = pcount(i) + 1
        End If
    End Do

    !Double the step of particles whose error is overly small, once enough
    !history is in memory. With per-particle steps a particle may only move up
    !a level when its current time is a multiple of the doubled step, so it
    !stays synchronised with every level below it. No doubling once the end
    !time is reached, so that all particles can resynchronise
    If (.not. Finishing) then
        If (IndivSteps == 1) then
            Do i = 0,n-1
                If (active(i) .and. (err(i) < relerr*0.01) .and. (pcount(i) >= 7) .and. &
                    (mod(tcur(i), 2*hstep(i)) == 0) .and. (hstep(i) < MaxStep)) then
                    Call DoubleHistory(i)
                    hstep(i) = hstep(i) * 2
                    pcount(i) = 0
                End If
            End Do
        Else If (all(err < relerr*0.01) .and. (pcount(0) >= 7) .and. (hstep(0) < MaxStep)) then
            Do i = 0,n-1
                Call DoubleHistory(i)
            End Do
            hstep = hstep * 2
            pcount = 0
        End If
    End If

    !Keep track of how much time has elapsed
    CurrentTime = tblock * TickSize
    t = t + 1
    Synced = all(tcur == tblock)

    !Log roughly evenly in time; positions and energy are only consistent
    !when every particle is at the same time
    If ((Logging == 1) .and. Synced .and. (tblock >= NextLog)) then
        E1 = SystemEnergy()
        Write(2,*) CurrentTime,',', d(0,0,0),',',d(0,0,1),',',d(0,0,2),',', s(0,0),',', E1/E0
        Write(3,*) CurrentTime,',', d(0,1,0),',',d(0,1,1),',',d(0,1,2),',', s(0,1)
        Write(4,*) CurrentTime,',', d(0,2,0),',',d(0,2,1),',',d(0,2,2),',', s(0,2)
        Write(7,*) CurrentTime,',', d(0,3,0),',',d(0,3,1),',',d(0,3,2),',', s(0,3)
        Write(8,*) CurrentTime,',', d(0,4,0),',',d(0,4,1),',',d(0,4,2),',', s(0,4)
        Write(9,*) CurrentTime,',', d(0,5,0),',',d(0,5,1),',',d(0,5,2),',', s(0,5)
        Write(10,*) CurrentTime,',', d(0,6,0),',',d(0,6,1),',',d(0,6,2),',', s(0,6)
        NextLog = tblock + LogInterval
    End If

    !Mechanism for printing out a progress update in 20% increments
    !Can probably be done in a better way
    If (CurrentTime / (length * year) > 0.2) Then
        If (CurrentTime / (length * year) > 0.4) Then
            If (CurrentTime / (length * year) > 0.6) then
                If (CurrentTime / (length * year) > 0.8) then
                    If (frac == 6) then
                        Write(6,*) "80% Done"
                        frac = 8
                    End If
                else
                If (frac == 4) then
                        Write(6,*) "60% Done"
                        frac = 6
                    End If
                End If
            else
                If (frac == 2) then
                        Write(6,*) "40% Done"
                        frac = 4
                End If
            End If
        else
            If (frac == 0) then
                Write(6,*) "20% Done"
                frac = 2
            End If
        End If
    End If

    !Stop once the end time is reached and all particles are synchronised
    If (tblock >= Tend) Finishing = .true.
    If (Finishing .and. Synced) Exit
End Do
Write(6,*) "100% Done!"
!Separations for the final printout
E1 = SystemEnergy()
!Close Log files
If (Logging == 1) then
    close(2)
    close(3)
    close(4)
    close(7)
    close(8)
    close(9)
    close(10)
End if

!State Final Conditions
Write(6,*) ""
Write(6,*) "Final Conditions"
Write(6,*) ""
Write(6,*) "Time Elapsed", CurrentTime / year, "Years"
Write(6,*) ""
Write(6,*) "Absolute distance to Sun (AU)"
Write(6,*) "Sun",s(0,0)/AU
Write(6,*) "Earth",s(0,1)/AU
Write(6,*) "Mars",s(0,3)/AU
Write(6,*) "Jupiter",s(0,2)/AU
Write(6,*) "Saturn",s(0,4)/AU
Write(6,*) "Uranus",s(0,5)/AU
Write(6,*) "Neptune",s(0,6)/AU


!Report Final Energy of System / Compare to Initial

!Loop through each body to find GPE of each
P = 0.
Vabs_Squared = 0.
!For each body
Do i = 0,n-1
        !For each other body
        Do j = 0,n-1
        !Ignore self
        If (i /= j) then
            !Find absolute separation from position vectors
            s(i,j) = ((r(i,0,0)-r(j,0,0))**2 + (r(i,1,0) -r(j,1,0))**2 + (r(i,2,0) - r(j,2,0))**2)**0.5
            !Sum calculated GPE
            P(i) = P(i) - G*M(i)*M(j)/s(i,j)
        End if
        End Do
        !Sum kinetic energy in each dimension (k)
        Do k = 0,2
            Vabs_Squared(i) = Vabs_Squared(i) + v(i,k,0)**2
        End Do
End Do
!Half to account for doubling up of counting in loop
P = P/2.
E1 = 0.
!Sum total energy
Do i = 0,n-1
    E1 = E1 +   0.5*M(i)*Vabs_Squared(i) + P(i)
End Do

!Report final energy and accuracy test
Write(6,*) ""
write(6,*) "Final Energy of System (J)"
write(6,*) E1
Write(6,*)
Write(6,*) "Percentage of Initial Energy Retained (Indicative of Sim Accuracy)"
write(6,*) E1/E0 * 100
Write(6,*) "Final timestep of each body (s)"
Write(6,*) hstep * TickSize
Write(6,*) "Blocks", t
Write(6,*) "Pairwise force evaluations", nforce
Write(6,*) "Rejected (redone) steps", nreject
!Stops program from closing automatically
Write(6,*) ""
Write(6,*) "Clock Time (s) ~", (Time() - systime)
call cpu_time(finish)
Write(6,*) "CPU time (s)", finish - start
Write(6,*) ""
End Do
read *, done




!Subroutine for seeding the random number generator
!From https://gcc.gnu.org/onlinedocs/gcc-4.6.1/gfortran/RANDOM_005fSEED.html
Contains

!Acceleration of particle i due to every other particle, given positions pos
subroutine accel(i, pos, acc)
    Integer(8), intent(in) :: i
    doubleprecision, intent(in) :: pos(0:6,0:2)
    doubleprecision, intent(out) :: acc(0:2)
    doubleprecision :: dij(0:2), sij
    Integer(8) :: jj
    acc = 0.
    Do jj = 0,n-1
        If (jj /= i) then
            dij = pos(jj,:) - pos(i,:)
            sij = sqrt(sum(dij**2))
            acc = acc + (G*M(jj)/sij**2)*dij/sij
        End If
    End Do
    nforce = nforce + n - 1
end subroutine accel

!Integral of the cubic through f at steps -3..0, from step 0 to step x, in
!units of the step size. x = 1 gives the usual ABM predictor
!(55 f0 - 59 f-1 + 37 f-2 - 9 f-3)/24; 0 < x < 1 predicts part way through a step
function ABpoly(x, f) result(res)
    doubleprecision, intent(in) :: x, f(0:2,-3:0)
    doubleprecision :: res(0:2), d1(0:2), d2(0:2), d3(0:2)
    !Backward differences
    d1 = f(:,0) - f(:,-1)
    d2 = f(:,0) - 2.*f(:,-1) + f(:,-2)
    d3 = f(:,0) - 3.*f(:,-1) + 3.*f(:,-2) - f(:,-3)
    res = x*f(:,0) + (x**2/2.)*d1 + (x**3/6. + x**2/4.)*d2 + (x**4/24. + x**3/6. + x**2/6.)*d3
end function ABpoly

!Rebuild particle i's history at half the spacing (interpolation, eqns 13 and 14)
subroutine HalveHistory(i)
    Integer(8), intent(in) :: i
    ai(i,:,0) = (1./128.) * (-5.* a(i,:,-4) + 28.* a(i,:,-3) - 70.* a(i,:,-2) + 140.* a(i,:,-1) + 35.* a(i,:,0))
    ai(i,:,1) = (1./128.) * (3.* a(i,:,-4) - 20.* a(i,:,-3) + 90.* a(i,:,-2) + 60.* a(i,:,-1) - 5.* a(i,:,0))
    vi(i,:,0) = (1./128.) * (-5.* v(i,:,-4) + 28.* v(i,:,-3) - 70.* v(i,:,-2) + 140.* v(i,:,-1) + 35.* v(i,:,0))
    vi(i,:,1) = (1./128.) * (3.* v(i,:,-4) - 20.* v(i,:,-3) + 90.* v(i,:,-2) + 60.* v(i,:,-1) - 5.* v(i,:,0))
    a(i,:,-2) = a(i,:,-1)
    a(i,:,-1) = ai(i,:,0)
    a(i,:,-3) = ai(i,:,1)
    v(i,:,-2) = v(i,:,-1)
    v(i,:,-1) = vi(i,:,0)
    v(i,:,-3) = vi(i,:,1)
end subroutine HalveHistory

!Rebuild particle i's history at double the spacing by omitting every second point
subroutine DoubleHistory(i)
    Integer(8), intent(in) :: i
    a(i,:,-1) = a(i,:,-2)
    a(i,:,-2) = a(i,:,-4)
    a(i,:,-3) = a(i,:,-6)
    v(i,:,-1) = v(i,:,-2)
    v(i,:,-2) = v(i,:,-4)
    v(i,:,-3) = v(i,:,-6)
end subroutine DoubleHistory

!Total energy from the current (synchronised) positions and velocities.
!Also fills s and d with the separations, used for logging and the final report
doubleprecision function SystemEnergy()
    Integer(8) :: ii, jj
    SystemEnergy = 0.
    s = 0.
    d = 0.
    Do ii = 0,n-1
        SystemEnergy = SystemEnergy + 0.5*M(ii)*sum(v(ii,:,0)**2)
        Do jj = 0,n-1
            If (ii /= jj) then
                d(ii,jj,:) = r(jj,:,0) - r(ii,:,0)
                s(ii,jj) = sqrt(sum(d(ii,jj,:)**2))
                !Each pair is met twice, so take half of each
                SystemEnergy = SystemEnergy - 0.5*G*M(ii)*M(jj)/s(ii,jj)
            End If
        End Do
    End Do
end function SystemEnergy

subroutine init_random_seed()

      INTEGER :: i, n, clock
      INTEGER, DIMENSION(:), ALLOCATABLE :: seed

      CALL RANDOM_SEED(size = n)
      ALLOCATE(seed(n))

      CALL SYSTEM_CLOCK(COUNT=clock)

      seed = clock + 37 * (/ (i - 1, i = 1, n) /)
      CALL RANDOM_SEED(PUT = seed)

      DEALLOCATE(seed)
end





















end program NBody

