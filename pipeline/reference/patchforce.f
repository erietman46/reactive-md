C     ==================================================================
C     Energy and forces of one pair of single-bond patchy particles.
C     Each particle is two sites of mass m/2:
C       A = centre of the Lennard-Jones particle
C       B = dummy site, |Rb-Ra| = 1 (constrained: LINCS/SHAKE/RATTLE)
C     Only positions and forces are used: no angles, no torques.
C
C       U = (1 - G1*G2)*U0(r) + G1*G2*Ub(r),    r = |R2a - R1a|
C
C     Input : R1a,R1b,R2a,R2b  (R2a = nearest image of R2a to R1a;
C             each B next to its own A, not wrapped separately)
C     Output: U, and F = -dU/dR on every site. The forces sum to zero.
C
C     1-G1*G2 is computed as Q1 + G1*Q2 with Q = Sstep(1-t), since
C     1-Sstep(t) = Sstep(1-t). This avoids subtracting nearly equal
C     numbers when both patches are aligned.
C     Change only Epsb and Uh to select another model.
C     ==================================================================
      Subroutine Patchforce(R1a,R1b,R2a,R2b,U,F1a,F1b,F2a,F2b)
      Implicit None

      Double Precision R1a(3),R1b(3),R2a(3),R2b(3),U
      Double Precision F1a(3),F1b(3),F2a(3),F2b(3)

      Double Precision Sigb,Epsb,Rh,Uh,Rcut,Tmax,Dth,Pi
      Parameter (Sigb = 0.534539d0 , Epsb = 10.244423d0)
      Parameter (Rh   = 0.85d0     , Uh   = -0.089525d0)
      Parameter (Rcut = 2.5d0      , Tmax = 27.0d0 , Dth = 3.0d0)
      Parameter (Pi   = 3.14159265358979d0)

      Integer K
      Double Precision E(3),D1(3),D2(3),R,R0,Rb,X1,X2,C1,C2,Cin,Cout
      Double Precision Sr6,Ecut,U0,Du0,Ub,Dub,T1,T2,G1,G2,Q,G,H1,H2
      Double Precision Dr,A1,A2,Al,X,O,Du,Dl,Um,F,Sstep,Dstep

      U = 0.0d0
      Do K=1,3
         F1a(K) = 0.0d0
         F1b(K) = 0.0d0
         F2a(K) = 0.0d0
         F2b(K) = 0.0d0
         E(K)   = R2a(K) - R1a(K)
      Enddo

      R = Dsqrt(E(1)**2 + E(2)**2 + E(3)**2)
      If (R.Ge.Rcut) Return

C     --- Ordinary LJ, truncated and shifted (Sig0 = Eps0 = 1) ---
      Ecut = 4.0d0*(Rcut**(-12) - Rcut**(-6))
      Sr6  = 1.0d0/R**6
      U0   = 4.0d0*(Sr6*Sr6 - Sr6) - Ecut
      Du0  = (4.0d0/R)*(6.0d0*Sr6 - 12.0d0*Sr6*Sr6)
      R0   = 2.0d0**(1.0d0/6.0d0)

      Q  = 1.0d0
      G  = 0.0d0
      Ub  = 0.0d0
      Dub = 0.0d0
      H1 = 0.0d0
      H2 = 0.0d0

      Do K=1,3
         E(K) = E(K)/R
      Enddo

      If (R.Lt.R0) Then

C     --- Cosines from the site positions ---
         X1 = 0.0d0
         X2 = 0.0d0
         Do K=1,3
            D1(K) = R1b(K) - R1a(K)
            D2(K) = R2b(K) - R2a(K)
            X1 = X1 + D1(K)**2
            X2 = X2 + D2(K)**2
         Enddo
         X1 = 1.0d0/Dsqrt(X1)
         X2 = 1.0d0/Dsqrt(X2)
         C1 = 0.0d0
         C2 = 0.0d0
         Do K=1,3
            D1(K) = D1(K)*X1
            D2(K) = D2(K)*X2
            C1 = C1 + D1(K)*E(K)
            C2 = C2 - D2(K)*E(K)
         Enddo

         Cin  = Dcos((Tmax - Dth)*Pi/180.0d0)
         Cout = Dcos((Tmax + Dth)*Pi/180.0d0)
         T1   = (C1 - Cout)/(Cin - Cout)
         T2   = (C2 - Cout)/(Cin - Cout)

         If (T1.Gt.0.0d0 .And. T2.Gt.0.0d0) Then
            G1 = Sstep(T1)
            G2 = Sstep(T2)
            G  = G1*G2
            Q  = Sstep(1.0d0-T1) + G1*Sstep(1.0d0-T2)
            H1 = Dstep(T1)*G2/(Cin - Cout)
            H2 = Dstep(T2)*G1/(Cin - Cout)

C     --- Double-well bond potential and its derivative ---
            Rb = R0*Sigb
            If (R.Le.Rb) Then
               Sr6 = (Sigb/R)**6
               Ub  = 4.0d0*Epsb*(Sr6*Sr6 - Sr6)
               Dub = (4.0d0*Epsb/R)*(6.0d0*Sr6 - 12.0d0*Sr6*Sr6)
            Else
               If (R.Le.Rh) Then
                  Um = -Epsb
                  Dl = Rh - Rb
                  Al = 72.0d0*Epsb/(Rb*Rb)
                  X  = (R - Rb)/Dl
               Else
                  Um = -1.0d0 - Ecut
                  Dl = Rh - R0
                  Al = 72.0d0/(R0*R0)
                  X  = (R - R0)/Dl
               Endif
               Du  = Uh - Um
               Al  = Al*Dl*Dl/Du
               O   = 1.0d0 - X
               Ub  = Um + Du*(Sstep(X) + 0.5d0*Al*X*X*O*O*O)
               Dub = (Du/Dl)*X*O*O*(Al*O + (30.0d0 - 1.5d0*Al)*X)
            Endif
         Endif
      Endif

C     --- Energy and its derivatives to r, C1 and C2 ---
      U  = Q*U0 + G*Ub
      Dr = Q*Du0 + G*Dub
      A1 = H1*(Ub - U0)
      A2 = H2*(Ub - U0)

C     --- Forces on the sites ---
      Do K=1,3
         F = -Dr*E(K)
         If (H1.Ne.0.0d0 .Or. H2.Ne.0.0d0) Then
            F = F - (A1*(D1(K) - C1*E(K)) - A2*(D2(K) + C2*E(K)))/R
            F1b(K) = -A1*( E(K) - C1*D1(K))*X1
            F2b(K) =  A2*( E(K) + C2*D2(K))*X2
         Endif
         F2a(K) =  F - F2b(K)
         F1a(K) = -F - F1b(K)
      Enddo

      Return
      End

      Double Precision Function Dstep(X)
      Implicit None

C     Derivative Of Sstep

      Double Precision X
      Dstep = 0.0d0
      If (X.Gt.0.0d0 .And. X.Lt.1.0d0)
     &     Dstep = 30.0d0*X*X*(1.0d0-X)*(1.0d0-X)
      Return
      End
