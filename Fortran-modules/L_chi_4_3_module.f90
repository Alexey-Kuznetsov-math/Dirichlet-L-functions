module L_chi_4_3_module
! provides functions for computing the Dirichlet L-function L(s,chi_{4,3}) and its derivative L'(s,chi_{4,3})
! for complex values of s (in quadruple precision)
! Here chi_{4,3} is a primitive Dirichlet character mod 4 (having values (chi(j),j=1,2,3,4)=(1,0,-1,0))
! When restricted to |Re(s)|<20, the accuracy (the scaled error |Value_computed-Value_exact|/max(1,|Value_exact|))
! is about 10^{-31} for |Im(s)|<100,  10^{-30} for |Im(s)|<1000, 10^{-29} for |Im(s)|<10 000, etc.
! Nonfinite inputs and |Im(s)|>7.0e18 return complex NaNs.
! -------------------------------------------------------------------------
! Author: Alexey Kuznetsov, with the help of ChatGPT (OpenAI)
! York University, Toronto, Canada
! Website: https://kuznetsovmath.ca/
! Email: akuznets@yorku.ca
!
! Created: 6-October-2026
! Last updated: 29-December-2026
!
! License: BSD 3-Clause (https://opensource.org/licenses/BSD-3-Clause)
!--------------------------------------------------------------------------
    implicit none
    private
    public :: L_4_3, L_4_3_prime

    integer, parameter :: qp=selected_real_kind(33,4931)
    integer, parameter :: chi(0:3)=[0,1,0,-1] ! values of Dirichlet character chi_{4,3}
    real(qp), parameter :: one=1.0_qp, pi=4*atan(one), ln2pi=log(2*pi)
    real(qp), parameter :: pi2=pi/2, lnpi2=log(pi2)
    complex(qp), parameter :: ii=(0.0_qp,one)
    real(qp), parameter :: switch_height=400.0_qp, max_height=7.0e18_qp
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! Precomputed parameters for ln_gamma and psi.
    complex(qp), parameter :: c(1:10)=&
    (/(5.24616021279591452486366931886507231e-18_qp,-7.28858517089204357378285631098968017e-19_qp),&
    (-1.03645727946895950202973370696517980e-14_qp,-4.91235660742904730225402198655414545e-16_qp),&
    (2.83116216383233958589589637252505638e-12_qp,1.77570368606396873629631397951997996e-12_qp),&
    (-1.40944973572617784675246296142057149e-10_qp,-3.53502539895230844271539953919813180e-10_qp),&
    (-5.20787854697287794169176796369336582e-9_qp,1.94617502015990090067084029863278257e-8_qp),&
    (3.47966411442394778440342480541775312e-7_qp,-3.33535383403921029829086583875030695e-7_qp),&
    (-3.18843642498486831790083135535258358e-6_qp,-1.82958014796132699877266562780625476e-6_qp),&
    (-5.57562016424223636703328227099497974e-5_qp,4.92679042937267561935689700370687005e-5_qp),&
    (1.38643273928272474218148558674608392e-3_qp,4.83806934765748596342211686330260287e-4_qp),&
    (-1.59803102233662871107318165146306651e-2_qp,-1.52516955883481628555080732879825731e-2_qp)/)
    real(qp), parameter :: c_r(10) = [ &
        8.38343225530011439082309752725882187e-2_qp, -6.74430082338650078957962313610703220e-2_qp, &
        -2.70213900992268839762892525434748157e-2_qp, 1.57803808804528694981326494005746286e-2_qp, &
        2.33954804824275664453236597530851904e-2_qp, 2.52284396609808043688885398749700275e-2_qp, &
        2.30809809521001645590635555499840879e-2_qp, 1.83501055870866307420764135274564410e-2_qp, &
        1.21423902396302907922628772466779253e-2_qp, 5.29059031423024471955612225192891902e-3_qp ]
    complex(qp), parameter :: lambda_c(1:10)=&
    (/(6.02971195313860842539370931670450114_qp,6.11437996129723446402665525970436514_qp),&
    (5.56804054759171092241042892117635281_qp,4.85457153733643031933210712482122880_qp),&
    (5.15844569491674055604349517690042181_qp,3.90327112121204740598345590376013661_qp),&
    (4.76871586259457801768396785533919680_qp,3.12556145061703120318850853810674408_qp),&
    (4.38341245174507563739820419799248207_qp,2.47337891615845342867937611036767555_qp),&
    (3.99133784291107400227962001230393159_qp,1.94137541852531086840355444808637554_qp),&
    (3.66958804329562827823962808418181359_qp,1.56236796729048577916994524331369589_qp),&
    (3.46159050180126136182926728376695136_qp,1.12410611018322832754089391206660747_qp),&
    (3.15765276731885888010820360687494277_qp,6.55786691120793104689870709013343090e-1_qp),&
    (2.76850563819759711075932558400262024_qp,2.34600416035934699487584444243166950e-1_qp)/)
    real(qp), parameter :: lambda_r(10) = [ &
        2.18124521405284135318527507076287705_qp, 1.84252251506495844651969378580123083_qp, &
        1.65768924207144731540686634527932492_qp, 1.36817642421453973550980633810027734_qp, &
        1.25980243023253236269819828718601771_qp, 1.17271186374413119803174350058265146_qp, &
        1.10507741943276034796403254535216293_qp, 1.05533682765507104656603577401315009_qp, &
        1.02210293012682038807462088453101857_qp, 1.00414527528635943285444465013050254_qp ]
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! 40-point quadrature for r = mod(n,4). For odd r, negate the nodes.
! The phase multiplying the weights is included in w in L_40.
    complex(qp), parameter :: lambda_r0(40) = [ &
        (4.5742007671113259677643668052594534e0_qp,-4.2583808481907110371204468607031182e0_qp), &
        (4.1878776410505164804798515082780669e0_qp,-3.8789271438567669607649868667357326e0_qp), &
        (3.8667569970828733451043123290292638e0_qp,-3.5641450557481213961867147072609497e0_qp), &
        (3.5790782468503411788881550609372540e0_qp,-3.2826949922922551431454809879002344e0_qp), &
        (3.3127298702775655204850853783841676e0_qp,-3.0226335842719493201889951999870499e0_qp), &
        (3.0614751441270547144612823887850576e0_qp,-2.7778205277853863125317978931310668e0_qp), &
        (2.8215721219606608709537153736562796e0_qp,-2.5445836664434913368798911950864886e0_qp), &
        (2.5905509667013326952993907821080938e0_qp,-2.3205153587170460376378952392927463e0_qp), &
        (2.3666670757700363431417871824936096e0_qp,-2.1039372550538630282023339302616217e0_qp), &
        (2.1486193915518023700516826629574406e0_qp,-1.8936247066664872463307882452333666e0_qp), &
        (1.9353925182074677581547028247806254e0_qp,-1.6886437358407803555341935511403523e0_qp), &
        (1.7261716239814494131792794934873813e0_qp,-1.4882397834415452736858151194090200e0_qp), &
        (1.5203160426671690912064080520820671e0_qp,-1.2917572280697720837052997595926649e0_qp), &
        (1.3173905786437933022835308322098293e0_qp,-1.0985961135359907304972771274268240e0_qp), &
        (1.1172516531796869209645735530940447e0_qp,-9.0823603483264791895879276695014845e-1_qp), &
        (9.2017396538503022798432443295821826e-1_qp,-7.2039078280083899094886447866773821e-1_qp), &
        (7.2693362643999563866729345211448166e-1_qp,-5.3545319021524551975645566219664688e-1_qp), &
        (5.3829779630166690293511036652813881e-1_qp,-3.5548554349965623465549947376450471e-1_qp), &
        (3.5226684438075211581787419022312762e-1_qp,-1.8455630485168748738687579207778032e-1_qp), &
        (1.6178129624241809019026772814847750e-1_qp,-2.3284394999625051272109884760232459e-2_qp), &
        (-3.6975759079614850042693797781794318e-2_qp,1.3529797047408770300104428571257017e-1_qp), &
        (-2.4046388051846466622074624593570395e-1_qp,2.9666948244861927451357783681763789e-1_qp), &
        (-4.4481485527394650160865651128569475e-1_qp,4.6189195939774325844270349133552363e-1_qp), &
        (-6.4831926062830310795136489948654348e-1_qp,6.3109690301172072315807710329504049e-1_qp), &
        (-8.5086225824455347926177113676719987e-1_qp,8.0472297710898106318362861483720743e-1_qp), &
        (-1.0533033526342281209211771437301580e0_qp,9.8318671406469329043069410323243654e-1_qp), &
        (-1.2568127048905532906057692936772905e0_qp,1.1665334648226899730791894004056468e0_qp), &
        (-1.4623780071546876670095010751785355e0_qp,1.3545589271856708904206163379801707e0_qp), &
        (-1.6707117772937228158617659265838532e0_qp,1.5471141281613995148330988299869459e0_qp), &
        (-1.8823949190390626207178296446168564e0_qp,1.7442826654186767015716316623498053e0_qp), &
        (-2.0980388631054946585803341749244078e0_qp,1.9464168279515781454181340231680014e0_qp), &
        (-2.3183983730970722228510407051893452e0_qp,2.1541271732807118714797488171179519e0_qp), &
        (-2.5444543791063092527800742542062038e0_qp,2.3682903698372625617890756639046017e0_qp), &
        (-2.7775059915517016400900465241195756e0_qp,2.5901070294629526120879092813844790e0_qp), &
        (-3.0193168607848727690852809195259004e0_qp,2.8212366788406106800293099392525729e0_qp), &
        (-3.2723846309722273816680424000878526e0_qp,3.0640633493172086799966524304452846e0_qp), &
        (-3.5404817494948809393927818941051899e0_qp,3.3222290037707687372437515590994562e0_qp), &
        (-3.8298797323228795377329812662684658e0_qp,3.6018354000386723103039640482672051e0_qp), &
        (-4.1527415916654451506672115769167254e0_qp,3.9147685603348665609557746104847732e0_qp), &
        (-4.5409474711584413517702274613901995e0_qp,4.2922408517791114657871877702686094e0_qp) ]
    complex(qp), parameter :: omega_r0(40) = [ &
        (8.6999987251821803528018550820299486e-18_qp,8.5381240893169913064589985887700122e-18_qp), &
        (2.5482051018395318137304741980625817e-15_qp,1.1210390895693088143945609570056880e-15_qp), &
        (1.9145320414302382651494483175907465e-13_qp,2.1582821724785833886075521212478021e-14_qp), &
        (6.6482904492503017327806688093790914e-12_qp,-1.0730326042008161046239832171501965e-12_qp), &
        (1.3389645570467001857897499146741969e-10_qp,-5.8780017851752101735564933942746093e-11_qp), &
        (1.7477748228654260885550838199250559e-9_qp,-1.3412856077079146095334447279983859e-9_qp), &
        (1.5584688785268163811908466903312268e-8_qp,-1.9096581489175143296595772904825428e-8_qp), &
        (9.5029467925106417161883628318186413e-8_qp,-1.9209393149429080431017185608019144e-7_qp), &
        (3.5439761630105187754087533648123103e-7_qp,-1.4529260305312700657326640689356910e-6_qp), &
        (1.9601378217997931088299662203966716e-7_qp,-8.5747314723232704413311871845425000e-6_qp), &
        (-7.7881218536979184301909773183650228e-6_qp,-4.0425242999924369461326577284601747e-5_qp), &
        (-6.5386406416370003727237804978476482e-5_qp,-1.5456629178591675892173593913557329e-4_qp), &
        (-3.3545915455707617160223272293045335e-4_qp,-4.8369398021966037488313766175384402e-4_qp), &
        (-1.3020271579126545481204039939547927e-3_qp,-1.2415345807470069333447694885044314e-3_qp), &
        (-4.1175849607805849796027956631777905e-3_qp,-2.5744679951542027628184772761746853e-3_qp), &
        (-1.1036551964388199736385370355643990e-2_qp,-3.9675462451039682782439508898645285e-3_qp), &
        (-2.5368586229522008166323914447860355e-2_qp,-2.4463227277136105948133650427633159e-3_qp), &
        (-4.7396273939675214343352902688211728e-2_qp,1.0947157433703516634056993763777749e-2_qp), &
        (-6.0366785681411092399783380618815249e-2_qp,4.4457371158421091184289473729475982e-2_qp), &
        (-4.4108120889797685621879961131578344e-2_qp,7.3576157524546472355860040838375895e-2_qp), &
        (-2.1595593147752355616046828020693372e-2_qp,7.2643161163334993353707327211016849e-2_qp), &
        (-1.2034236782012403801857179076160338e-2_qp,5.5745146033275270221231519550411878e-2_qp), &
        (-1.0219783954884179533435019231720330e-2_qp,3.6725665892981886310010230174983120e-2_qp), &
        (-9.2305544314349280535390053823994418e-3_qp,2.0524538367103831261159547045299712e-2_qp), &
        (-6.8006985135061961455106461328049112e-3_qp,9.3238909275046767811089714598361757e-3_qp), &
        (-3.8722952537703595525911921166047874e-3_qp,3.3090144554857894830569600744460607e-3_qp), &
        (-1.7269205516140411477295509785848856e-3_qp,8.7357593215093755042500441393247962e-4_qp), &
        (-6.1778807131615774610452606868025398e-4_qp,1.4693674452438605919644144627534605e-4_qp), &
        (-1.7994657564548003506648198391573099e-4_qp,7.1404427788738424824241879876235211e-7_qp), &
        (-4.2730280575604169400471866874673287e-5_qp,-9.6622542504126029868525390553194800e-6_qp), &
        (-8.1753655123458579536414359188098362e-6_qp,-3.9309680861576858092930176739294616e-6_qp), &
        (-1.2288738990626621712645811569990263e-6_qp,-9.8495896406819411572706836136021945e-7_qp), &
        (-1.3870969099800453261382484203630291e-7_qp,-1.7714659660750630817750736342689818e-7_qp), &
        (-1.0727060684163517522522132819337952e-8_qp,-2.3478726276879176736063740424401362e-8_qp), &
        (-4.2605837827174864352097199101460274e-10_qp,-2.2623105566862312124228154935814594e-9_qp), &
        (9.9569604440778427264256862483629387e-12_qp,-1.5214460781721579126608467560610128e-10_qp), &
        (2.2675395135978852504316763955781856e-12_qp,-6.6296973464976305175585865095535203e-12_qp), &
        (1.1499818946961179842514143480871558e-13_qp,-1.6367607930781110483058888176065161e-13_qp), &
        (2.3045409068540703115123743573663958e-15_qp,-1.7342719123247536730594676879059119e-15_qp), &
        (1.2138622955124619863580080784639916e-17_qp,-3.3776560214742498854591047704355428e-18_qp) ]
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! Euler-Maclaurin coefficients for chi_{4,3} at a multiple of 4.
! b(k) is the coefficient of x**(2*k-2) in 1/(2*cosh(x)).
    real(qp), parameter :: b(75) = [ &
        one/2, -one/4, 5.0_qp/48, -61.0_qp/1440, 277.0_qp/16128, &
        -6.9611166225749559082892416225749559e-3_qp, 2.8212484050157661268772379883490995e-3_qp, &
        -1.1434095475824146459067093987728908e-3_qp, 4.6340646368871091920033718975517917e-4_qp, &
        -1.8781156692629724888538907973842441e-4_qp, 7.6117161108988309348178360760651637e-5_qp, &
        -3.0849123438850262587670039328907929e-5_qp, 1.2502678804729623689080787573557835e-5_qp, &
        -5.0671448607860131471627850996975993e-6_qp, 2.0536364599283501824022803157443425e-6_qp, &
        -8.3230750756401399088210227165927270e-7_qp, 3.3732152728316006683428439844236212e-7_qp, &
        -1.3671126564948367004048817969653140e-7_qp, 5.5406989011391034969373870351107187e-8_qp, &
        -2.2455606834768567975063846286938960e-8_qp, 9.1009146556228851584544913258648825e-9_qp, &
        -3.6884617805424382565758812340981104e-9_qp, 1.4948772536963381841251648335533785e-9_qp, &
        -6.0585093097808092522052714343624223e-10_qp, 2.4554213375004577297896214249480799e-10_qp, &
        -9.9514478502479404043829417160959645e-11_qp, 4.0331699005684759994153024898593349e-11_qp, &
        -1.6345821926249909062142142885788099e-11_qp, 6.6247121006980734733781203122266704e-12_qp, &
        -2.6848946853297869494531674671677217e-12_qp, 1.0881468298905441103712299664125348e-12_qp, &
        -4.4100929912466999796843959176381715e-13_qp, 1.7873433673835743625815057869264182e-13_qp, &
        -7.2438298223434209838157349124713798e-14_qp, 2.9358136468140030046000817589169975e-14_qp, &
        -1.1898404545940918426426802116156126e-14_qp, 4.8222417282004254513979044637763991e-15_qp, &
        -1.9543809588429582915795515178982335e-15_qp, 7.9208076815206221991214894952238805e-16_qp, &
        -3.2101824387799625371782763686233330e-16_qp, 1.3010379376201292584671343875816119e-16_qp, &
        -5.2729081521303004198263086700690199e-17_qp, 2.1370291808446963205993598493117589e-17_qp, &
        -8.6610530432560052805278362551012446e-18_qp, 3.5101925837270805481584792949083261e-18_qp, &
        -1.4226274695831345273831671404409467e-18_qp, 5.7656919640106826227793775205848318e-19_qp, &
        -2.3367469372427100598882225140460131e-19_qp, 9.4704786221615584596267517967409114e-20_qp, &
        -3.8382404146274610116767914419211181e-20_qp, 1.5555802476556465927484180763372740e-20_qp, &
        -6.3045292777244415595374029652753653e-21_qp, 2.5551294749072530123316136653950567e-21_qp, &
        -1.0355549710281114526089900652164090e-21_qp, 4.1969462156510020372807833326211077e-22_qp, &
        -1.7009582330119588823351490651780600e-22_qp, 6.8937240597980419127030327199804481e-23_qp, &
        -2.7939211257695987887935259617020342e-23_qp, 1.1323335818652344169309845931828940e-23_qp, &
        -4.5891751517021410880857163437074520e-24_qp, 1.8599226332498637535509310028333365e-24_qp, &
        -7.5379825073619955759340083810648405e-25_qp, 3.0550292396846179438250040660435042e-25_qp, &
        -1.2381567145071868419451357159028995e-25_qp, 5.0180601539430503009094907668548623e-26_qp, &
        -2.0337431775438461894870608765550313e-26_qp, 8.2424506389308636256631766912857324e-27_qp, &
        -3.3405394194000733296435742058154715e-27_qp, 1.3538696319100129044964400439822020e-27_qp, &
        -5.4870269441015463686187364667398395e-28_qp, 2.2238082586150728372980476856485234e-28_qp, &
        -9.0127553982594064985401985811364735e-29_qp, 3.6527321793220496975868886862834212e-29_qp, &
        -1.4803965917494642443654651995564331e-29_qp, 5.9998213974455361781110206407025443e-30_qp ]
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
contains

    function L_4_3(s) result(z)
        complex(qp), intent(in) :: s
        complex(qp) :: z, pair(2)
        pair=evaluate_L(s,.false.)
        z=pair(1)
    end function L_4_3

    function L_4_3_prime(s) result(pair)
        ! pair(1) = L(s,chi_{4,3}), pair(2) = L'(s,chi_{4,3}).
        complex(qp), intent(in) :: s
        complex(qp) :: pair(2)
        pair=evaluate_L(s,.true.)
    end function L_4_3_prime

    function evaluate_L(s,want_prime) result(f)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
        complex(qp), intent(in) :: s
        logical, intent(in) :: want_prime
        complex(qp) :: f(2), right(2)
        real(qp) :: nan
        logical :: invalid
        ! The height limit keeps floor(sqrt(2*|t|/pi)) in a signed 32-bit integer.
        invalid=.not.ieee_is_finite(s%re) .or. .not.ieee_is_finite(s%im)
        if (.not.invalid) invalid=abs(s%im)>max_height
        if (invalid) then
            nan=ieee_value(one,ieee_quiet_nan)
            f=cmplx(nan,nan,qp)
            return
        end if

        if (s%im==0 .and. s%re<0 .and. mod(s%re,2.0_qp)==-one) then
            ! L(-2k-1)=0. Only the derivative of the cosine contributes.
            f=0
            if (.not.want_prime) return
            right=regular_L(1-s,.false.)
            f(2)=exp(real(ln_gamma_half_plane(1-s),qp)+s%re*lnpi2)*right(1)%re
            if (mod(s%re,4.0_qp)==-3) f(2)=-f(2)
            return
        end if
        f=regular_L(s,want_prime)
    end function evaluate_L

    function reflection_factor(s,want_prime) result(X)
        ! X(s)=(2/pi)*(pi/2)**s*Gamma(1-s)*cos(pi*s/2), Re(s)<1/2.
        complex(qp), intent(in) :: s
        logical, intent(in) :: want_prime
        complex(qp) :: X(2), log_factor, u, factor
        real(qp) :: d, k

        X(2)=0
        if (abs(s%im)<200) log_factor=lnpi2*s+ln_gamma_half_plane(1-s)
        if (abs(s%im)<26) then
            ! Reduce the argument about an odd integer and avoid dividing by a small cosine.
            k=anint((s%re+1)/2)
            u=(pi/2)*cmplx(s%re-(2*k-1),s%im,qp)
            factor=(2/pi)*exp(log_factor)
            if (mod(k,2.0_qp)/=0) factor=-factor
            X(1)=factor*sin(u)
            if (want_prime) X(2)=X(1)*(lnpi2-psi_half_plane(1-s))+factor*(pi/2)*cos(u)
            return
        end if

        ! The omitted exponential has modulus at most exp(-26*pi).
        d=sign(one,s%im)
        if (abs(s%im)<200) then
            X(1)=exp(log_factor-d*(pi/2)*ii*s)/pi
        else if (s%im>0) then
            X(1)=X_upper(s)
        else
            X(1)=conjg(X_upper(conjg(s)))
        end if
        if (want_prime) X(2)=X(1)*(lnpi2-d*(pi/2)*ii-psi_half_plane(1-s))
    end function reflection_factor

    function regular_L(s,want_prime) result(f)
        complex(qp), intent(in) :: s
        logical, intent(in) :: want_prime
        complex(qp) :: f(2), g(4), z, X(2)
        real(qp) :: direct_length, competing_length, t
        integer :: n

        ! Use the same method at s and 1-s. The one-sum methods need Re(z)>=1/2.
        z=s
        if (s%re<0.5_qp) z=1-s
        t=abs(s%im)
        if (t<switch_height) then
            ! The Euler-Maclaurin cutoff is a multiple of 4.
            competing_length=abs(z)+68
        else
            ! Estimate the cost of both quadrature corrections in equivalent direct-sum terms.
            n=floor(sqrt(2*t/pi))
            competing_length=n+800
        end if

        ! For the derivative, use the scale of its first term, log(3)*3**(-Re(z)).
        direct_length=huge(one)
        if (z%re>4) direct_length=merge(3,1,want_prime)*exp(merge(78,75,want_prime)/(z%re-1))

        if (direct_length<competing_length .and. direct_length<=real(huge(0)-2,qp)) then
            g=main_sums(z,max(3,ceiling(direct_length)),want_prime,.false.)
            f=g(1:2)
        else if (t<switch_height) then
            n=4*floor(abs(z)/4)+68
            f=euler_maclaurin(z,n,want_prime)
        else
            ! The two-sum formula applies directly on both sides of the critical line.
            if (s%im>0) then
                f=L_40(s,n,want_prime)
            else
                f=conjg(L_40(conjg(s),n,want_prime))
            end if
            return
        end if

        if (s%re<0.5_qp) then
            X=reflection_factor(s,want_prime)
            if (want_prime) f(2)=X(2)*f(1)-X(1)*f(2)
            f(1)=X(1)*f(1)
        end if
    end function regular_L

    function euler_maclaurin(s,n,want_prime) result(f)
        ! The tail is n**(-s) times a series in (s)_{2k-2}/n**(2k-2).
        complex(qp), intent(in) :: s
        integer, intent(in) :: n
        logical, intent(in) :: want_prime
        complex(qp) :: f(2), p, dp, z, w, g(4)
        integer :: k, order
        real(qp) :: inv_n2, logn

        inv_n2=one/real(n,qp)**2
        ! At small heights the tail decays faster. Use fewer coefficients there.
        order=min(size(b),n/2,34+n/8)
        ! In each step p <- b(k) + w*p/n**2, with dw/ds = 2*z-1.
        p=b(order)
        dp=0
        do k=order-1,1,-1
            z=s+2*k-1
            w=(z-1)*z
            if (want_prime) dp=(w*dp+(2*z-1)*p)*inv_n2
            p=b(k)+w*p*inv_n2
        end do
        logn=log(real(n,qp))
        w=exp(-s*logn)
        f(1)=w*p
        f(2)=0
        if (want_prime) f(2)=-logn*f(1)+w*dp
        g=main_sums(s,n-1,want_prime,.false.)
        f=f+g(1:2)
    end function euler_maclaurin

    function L_40(s,n,want_prime) result(f)
        ! Specialization to chi_{4,3} of the quadrature in A. Kuznetsov,
        ! Simple and accurate approximations to Dirichlet L-functions,
        ! https://arxiv.org/abs/2610.10595, equations (4)-(6).
        ! The supplied weights include the normalization. Differentiate at fixed N.
        complex(qp), intent(in) :: s
        integer, intent(in) :: n
        logical, intent(in) :: want_prime
        complex(qp) :: f(2), g(4), X, dX, w, first(2), second(2), &
            lp(40), shift(40)
        real(qp) :: m, logm
        integer :: r
        complex(qp), parameter :: phase(0:3)=[(one,0.0_qp),-ii,ii,(-1.0_qp,0.0_qp)]

        m=real(n,qp)+0.5_qp
        logm=log(m)
        g=main_sums(s,n,want_prime,.true.)

        X=X_upper(s)
        if (want_prime) dX=X*(lnpi2+ii*(pi/2)-psi_half_plane(s))

        r=mod(n,4)
        ! Absorb (-1)**(n/4)*phase(r) in w. Its reciprocal in the dual correction
        ! is the conjugate of the same phase.
        w=(-1)**(n/4)*phase(r)*exp(-s*logm)
        lp=log(1+(-1)**r*ii*lambda_r0/m)
        shift=(-1)**r*pi2*m*lambda_r0

        first=w*correction(s)
        if (s%re==0.5_qp) then
            second=conjg(first)
        else
            second=(1/(m*w))*conjg(correction(1-conjg(s)))
        end if

        g(1)=g(1)-first(1)
        g(3)=g(3)-second(1)

        f(1)=g(1)+X*g(3)
        f(2)=0

        if (want_prime) then
            ! Apply the product rule after scaling.
            ! The argument 1-conjg(s) reverses the sign in g(4).
            first(2)=first(2)-logm*first(1)
            second(2)=second(2)-logm*second(1)
            g(2)=g(2)-first(2)
            g(4)=g(4)+second(2)
            f(2)=g(2)+dX*g(3)+X*g(4)
        end if

    contains

        function correction(z) result(p)
            complex(qp), intent(in) :: z
            complex(qp) :: p(2), ep(40)

            ep=omega_r0*exp(-shift-z*lp)
            p(1)=sum(ep)
            p(2)=0
            if (want_prime) p(2)=-sum(lp*ep)
        end function correction

    end function L_40

    function X_upper(s) result(X)
        ! For Im(s)>=200, combine Stirling's formula with log(X)
        ! so the two real terms of size pi*t/2 cancel before evaluation.
        ! Write log(-2*i*s/(pi*e)) = q + log(z), with q integral and z near 1.
        ! The large phase -q*aint(t) is then exact in binary128. A single
        ! rounded phase of size t*log(t) would lose several additional bits.
        complex(qp), intent(in) :: s
        complex(qp) :: X, z, delta
        real(qp) :: q, whole
        q=anint(log(s%im)-lnpi2-1)
        whole=aint(s%im)
        z=(-ii*s)/(pi2*exp(q+1))
        delta=cmplx(s%re-0.5_qp,s%im-whole,qp)
        X=exp(-ii*(q*whole))*exp(0.5_qp-ii*(pi/4)-q*delta-(s-0.5_qp)*log(z)-stirling_tail(s))
    end function X_upper

    function main_sums(s,x,want_prime,want_dual) result(f)
        ! f(1:2) = sum chi(n)*n^(-s) and its s-derivative, 1 <= n <= x.
        ! f(3:4) = sum chi(n)*n^(s-1) and its s-derivative when want_dual is set.
        complex(qp), intent(in) :: s
        integer, intent(in) :: x
        logical, intent(in) :: want_prime, want_dual
        complex(qp) :: f(4)

        integer, parameter :: primes(*)=[5,7,11,13,17,19,23,29,31,37,41,43,47,53,59, &
            61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137, &
            139,149,151,157,163,167,173,179,181,191,193,197,199,211,223,227, &
            229,233,239,241,251,257,263,269,271,277,281,283,293,307,311,313, &
            317,331,337,347,349,353,359,367,373,379,383,389,397,401,409,419, &
            421,431,433,439,443,449,457,461,463,467,479,487,491,499,503,509, &
            521,523,541,547,557,563,569,571,577,587,593,599,601,607,613,617, &
            619,631,641,643,647,653,659,661,673,677,683,691,701,709,719,727, &
            733,739,743,751,757,761,769,773,787,797,809,811,821,823,827,829, &
            839,853,857,859,863,877,881,883,887,907,911,919,929,937,941,947, &
            953,967,971,977,983,991,997]
        integer, parameter :: num_primes=size(primes)
        real(qp), parameter :: ln3=log(3.0_qp), logp(num_primes)=log(real(primes,qp))
        integer, parameter :: max_power=int(log(real(huge(0),qp))/ln3)
        complex(qp) :: up(num_primes), vp(num_primes), u, v, u3

        ! Even terms vanish. Group n coprime to 6 by the largest a such that 3**a * n <= x.
        ! Both sums use chi(n) and the derivative weights are log(n).
        complex(qp) :: terms(0:max_power,2), weighted(0:max_power,2)
        integer :: k, m, amax
        real(qp) :: lm
        logical :: compute_dual

        f=0
        if (x<1) return
        compute_dual=want_dual .and. s%re/=0.5_qp
        amax=log3_floor(x)
        terms=0
        if (want_prime) weighted=0

        ! Group products of primes >=5 by their largest prime. The call to combine supplies n=1.
        do k=1,num_primes
            if (primes(k)>x) exit
            up(k)=chi(mod(primes(k),4))*exp(-s*logp(k))
            if (compute_dual) vp(k)=1/(primes(k)*up(k))
            call add_odd(x/primes(k),k,up(k),vp(k),logp(k))
        end do

        ! Remaining cofactors m>1 are coprime to 6 and have no listed prime factor.
        ! Trial division may stop at sqrt(m) since the primes are consecutive.
        cofactors: do m=primes(num_primes)+2,x,2
            if (mod(m,3)==0) cycle cofactors
            do k=1,num_primes
                if (primes(k)**2>m) exit
                if (mod(m,primes(k))==0) cycle cofactors
            end do
            lm=log(real(m,qp))
            u=chi(mod(m,4))*exp(-s*lm)
            if (compute_dual) v=1/(m*u)
            call add_odd(x/m,num_primes,u,v,lm)
        end do cofactors

        ! Differentiate n**(-s) with a minus sign. On the critical line
        ! the dual sum and its derivative follow by conjugation.
        u3=chi(3)*exp(-ln3*s)
        call combine(u3,1,f(1),f(2))
        f(2)=-f(2)
        if (compute_dual) then
            call combine(1/(3*u3),2,f(3),f(4))
        else if (want_dual) then
            f(3)=conjg(f(1))
            f(4)=-conjg(f(2))
        end if

    contains

        integer function log3_floor(n) result(a)
            ! Use integer division to include exact powers of 3 in the correct group.
            integer, intent(in) :: n
            integer :: q
            q=n
            a=0
            do while (q>=3)
                q=q/3
                a=a+1
            end do
        end function log3_floor

        recursive subroutine add_odd(q,last,term,dual,logn)
            ! q=floor(x/n). For a new factor p, floor(x/(n*p)) equals q/p
            ! in integer arithmetic. Each step divides q by at least 5.
            integer, intent(in) :: q,last
            complex(qp), intent(in) :: term,dual
            real(qp), intent(in) :: logn
            complex(qp) :: next_dual
            real(qp) :: next_log
            integer :: a,j

            a=log3_floor(q)
            terms(a,1)=terms(a,1)+term
            if (want_prime) weighted(a,1)=weighted(a,1)+logn*term
            if (compute_dual) then
                terms(a,2)=terms(a,2)+dual
                if (want_prime) weighted(a,2)=weighted(a,2)+logn*dual
            end if
            if (q<5) return ! No further prime factor >=5 is possible.
            ! The next prime cannot exceed the previous one. This avoids duplicates.
            next_dual=0
            next_log=0
            do j=1,last
                if (primes(j)>q) exit
                if (compute_dual) next_dual=dual*vp(j)
                if (want_prime) next_log=logn+logp(j)
                call add_odd(q/primes(j),j,term*up(j),next_dual,next_log)
            end do
        end subroutine add_odd

        subroutine combine(r,col,total,log_total)
            complex(qp), intent(in) :: r
            integer, intent(in) :: col
            complex(qp), intent(out) :: total,log_total
            complex(qp) :: tail,log_tail
            integer :: a

            ! Only n=1 reaches amax. Start Horner's rule with its contribution.
            tail=1
            total=1
            log_tail=0
            log_total=0
            do a=amax-1,0,-1
                tail=tail+terms(a,col)
                if (want_prime) then
                    log_tail=log_tail+weighted(a,col)
                    log_total=log_tail+r*(log_total+ln3*total)
                end if
                total=tail+r*total
            end do
        end subroutine combine
    end function main_sums

    function stirling_tail(z) result(f)
        complex(qp), intent(in) :: z
        complex(qp) :: f, w
        real(qp), parameter :: d1=one/12, d2=-one/360, d3=one/1260,&
            d4=-one/1680, d5=one/1188, d6=-691.0_qp/360360, d7=one/156
        w=z**(-2)
        f=(d1+w*(d2+w*(d3+w*(d4+w*(d5+w*(d6+w*d7))))))/z
    end function stirling_tail

    function ln_gamma_half_plane(z) result(f)
        ! Computes the logarithm of the Gamma function in the half-plane Re(z)>=0.5
        complex(qp), intent(in) :: z
        complex(qp) :: f, w
        if (abs(z)>200) then  ! use Stirling's asymptotic formula
            f=(z-0.5_qp)*log(z)-z+ln2pi/2+stirling_tail(z)
            return
        end if
        w=merge(z-1,z,z%re>=1.5_qp)
        f=sum(c/(w+lambda_c)+conjg(c)/(w+conjg(lambda_c))+c_r/(w+lambda_r)) &
            +(w+0.5_qp)*log(w+1)-(w+1)+ln2pi/2
        if (z%re<1.5_qp) f=f-log(z)
    end function ln_gamma_half_plane

    function psi_half_plane(z) result(f)
        ! psi(z)=Gamma'(z)/Gamma(z). Negative real parts occur only in the large-height quadrature region.
        complex(qp), intent(in) :: z
        complex(qp) :: f, w
        real(qp), parameter :: q1=one/12, q2=-one/120, q3=one/252,&
                  q4=-one/240, q5=one/132, q6=-691.0_qp/32760, q7=one/12, q8=3617.0_qp/8160
        if (abs(z)>200) then  ! use asymptotic formula 5.11.2 in https://dlmf.nist.gov/5.11
            w=z**(-2)
            f=log(z)-0.5_qp/z-w*(q1+w*(q2+w*(q3+w*(q4+w*(q5+w*(q6+w*(q7-w*q8)))))))
            return
        end if
        w=merge(z-1,z,z%re>=1.5_qp)
        f=-sum(c/(w+lambda_c)**2+conjg(c)/(w+conjg(lambda_c))**2+c_r/(w+lambda_r)**2) &
            +log(w+1)-0.5_qp/(w+1)
        if (z%re<1.5_qp) f=f-1/z
    end function psi_half_plane

end module L_chi_4_3_module
