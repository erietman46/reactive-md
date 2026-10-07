      Function RandomNumber()
      Implicit None

C     Generate Uniformly Distributed Random Number Between 0 And 1

      Integer Mj,My(55),Iff,In,Inp,T1

      Double Precision RandomNumber
     
      Save Iff,In,Inp,My
      Data Iff /0/

      If(Iff.Eq.0)Then

C     Initialize

         Iff=1

         Call System_Clock(T1)
         Call System_Clock(T1)

         My(1)  = Mod(Abs(161803398-Abs(T1)),1000000000)
         My(2)  =  483566687
         My(3)  =  737560747
         My(4)  =  516799733
         My(5)  =  982356006
         My(6)  =   52593655
         My(7)  =  227486760
         My(8)  =  441594075
         My(9)  =  516720180
         My(10) =  643327729
         My(11) =  509429016
         My(12) =  320004460
         My(13) =  516011075
         My(14) =  813784493
         My(15) =   51309829
         My(16) =  128465176
         My(17) =  460303796
         My(18) =  486412480
         My(19) =  202752418
         My(20) =  108989953
         My(21) =   69928712
         My(22) =  470910613
         My(23) =  752179886
         My(24) =  957747587
         My(25) =  654001585
         My(26) =  815397404
         My(27) =  765880083
         My(28) =  292965378
         My(29) =  834095213
         My(30) =  943596725
         My(31) =  264698971
         My(32) =  242235011
         My(33) =  482447401
         My(34) =  502105979
         My(35) =  838797330
         My(36) =  148603522
         My(37) =  818130946
         My(38) =   55174241
         My(39) =  465878603
         My(40) =  119687049
         My(41) =   94367292
         My(42) =  345451849
         My(43) =  590754940
         My(44) =  929911739
         My(45) =  174836311
         My(46) =  347063515
         My(47) =  460955956
         My(48) =  641722347
         My(49) =  614080767
         My(50) =    4644236
         My(51) =  886186816
         My(52) =  848552132
         My(53) =  922330700
         My(54) =  182686819
         My(55) =  568624551
       
         In=0
         Inp=31

         Do T1=1,1000
            In=In+1
            If(In.Eq.56)In=1
            Inp=Inp+1
            If(Inp.Eq.56)Inp=1
            Mj=My(In)-My(Inp)
            If(Mj.Lt.0)Mj=Mj+1000000000
            My(In)=Mj 
         Enddo
      Endif

C     Substraction Method

      In=In+1
      If(In.Eq.56)In=1
      Inp=Inp+1
      If(Inp.Eq.56)Inp=1
      Mj=My(In)-My(Inp)
      If(Mj.Lt.0)Mj=Mj+1000000000
      My(In)=Mj
      RandomNumber=Dble(Mj)*1.0d-9

      Return
      End
