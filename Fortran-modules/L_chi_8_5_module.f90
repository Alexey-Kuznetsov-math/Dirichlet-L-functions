module L_chi_8_5_module
! provides functions for computing the Dirichlet L-function L(s,chi_{8,5}) and its derivative L'(s,chi_{8,5})
! for complex values of s (in quadruple precision)
! Here chi_{8,5} is a primitive Dirichlet character mod 8 (having values (chi(j),j=1,2,3,4,5,6,7,8)=(1,0,-1,0,-1,0,1,0))
! When restricted to |Re(s)|<20, the accuracy (the scaled error |Value_computed-Value_exact|/max(1,|Value_exact|))
! is about 10^{-31} for |Im(s)|<100,  10^{-30} for |Im(s)|<1000, 10^{-29} for |Im(s)|<10 000, etc.
! Nonfinite inputs and |Im(s)|>3.5e18 return complex NaNs.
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
    public :: L_8_5, L_8_5_prime

    integer, parameter :: qp=selected_real_kind(33,4931)
    integer, parameter :: chi(0:7)=[0,1,0,-1,0,-1,0,1] ! values of Dirichlet character chi_{8,5}
    real(qp), parameter :: one=1.0_qp, pi=4*atan(one), ln2pi=log(2*pi)
    real(qp), parameter :: pi4=pi/4, lnpi4=log(pi4), sqrt2=sqrt(2.0_qp)
    complex(qp), parameter :: ii=(0.0_qp,one), one_c=(one,0.0_qp)
    real(qp), parameter :: switch_height=400.0_qp, max_height=3.5e18_qp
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
! 40-point quadrature for r = mod(n,8). For odd r, negate the nodes.
! The phase multiplying the weights is included in w in L_40.
    complex(qp), parameter :: lambda_r0(40) = [ &
        (6.50451701967240393998294964789714161_qp,-6.42006248738166855587131911256309634_qp), &
        (5.95954639406193590035031402848578746_qp,-5.86857690297395849453808055587796451_qp), &
        (5.50672921965280486470943572729963717_qp,-5.40978130662923305827209634856228717_qp), &
        (5.10122894005182433122510450978749153_qp,-4.99840675727947202620024267903656481_qp), &
        (4.72595292734508409343054547668949934_qp,-4.61717507358248347713522188626686127_qp), &
        (4.37210472746826546157109246167267640_qp,-4.25717059014572902969367014686046808_qp), &
        (4.03441220001236246743469951986913905_qp,-3.91302331667974047470420947394264994_qp), &
        (3.70940399496944671048558850208273839_qp,-3.58116694860712883316320628962139202_qp), &
        (3.39464516149412536352297875115193291_qp,-3.25906141859918142360502981338657772_qp), &
        (3.08835395156003247121037974327671619_qp,-2.94479592505375895972586493449207947_qp), &
        (2.78919442582810550522995597371095008_qp,-2.63687158450579349414393336025748039_qp), &
        (2.49614743772844961287720740458973475_qp,-2.33408358862494030377583077245672660_qp), &
        (2.20839269422754128612823215981413762_qp,-2.03544402539861817770436958948537561_qp), &
        (1.92517870439534063232338658998049267_qp,-1.74004271844598372268869001067359908_qp), &
        (1.64581536112205839365332012246004726_qp,-1.44670649002061600690962981561001937_qp), &
        (1.37022815918045648747906529948655868_qp,-1.15351739479333261613839293216746852_qp), &
        (1.10058884998311420141225329274545614_qp,-8.58132499653510132145164417240696275e-1_qp), &
        (8.42562176299166414401504108218246042e-1_qp,-5.61152228741095880845555098914350161e-1_qp), &
        (5.99914575878185275805907027600754627e-1_qp,-2.70777267930885591471059558195738223e-1_qp), &
        (3.64197879226194409680742450796959888e-1_qp,6.88100150963552047035394879086205281e-3_qp), &
        (1.40758417647578359003746941983471118e-1_qp,2.92865072830701764914073347864366694e-1_qp), &
        (-2.90282237586709544446072298730856125e-1_qp,6.36778911192018189613420005826674216e-1_qp), &
        (-5.91038503562831356369469179257397884e-1_qp,8.59688961714757690686298108607140764e-1_qp), &
        (-8.77499817342690856487998898848179652e-1_qp,1.10868461207178555988160264976670952_qp), &
        (-1.16162213598828282088907589625068067_qp,1.37388983742308554750363568953181291_qp), &
        (-1.44891672288962453202878372466424939_qp,1.64847273932418864489353634249100733_qp), &
        (-1.74005960093932387071028000614254541_qp,1.92825501934282458475150866695229453_qp), &
        (-2.03454174462501446374950932545220988_qp,2.21208902103710465593722961534761808_qp), &
        (-2.33242569996629211526979920333505555_qp,2.50035454229838430897676348515974659_qp), &
        (-2.63441082218653803060097817153568773_qp,2.79384692161494808186253026292427387_qp), &
        (-2.94153509986022524928836104657351194_qp,3.09345997949605590654602332350338114_qp), &
        (-3.25504310597126363005768050054640183_qp,3.40024007531143611074147612109403372_qp), &
        (-3.57643028057392484140690986751940158_qp,3.71552185041182306387432942337765982_qp), &
        (-3.90758853647926789003976175248190800_qp,4.04108123193786249823583291069911410_qp), &
        (-4.25104099236144613464587586218189420_qp,4.37935201343332087856717710068820974_qp), &
        (-4.61034080906758787256669006754175623_qp,4.73380942029415006603010267657954058_qp), &
        (-4.99084475311183074848827457202457554_qp,5.10973383264611273392095800878582166_qp), &
        (-5.40145020632689880252729171174070793_qp,5.51593628696531795699230305891213608_qp), &
        (-5.85940292946034788234969671322678503_qp,5.96953842327545151879409372948704060_qp), &
        (-6.40989067820264915484747932334213686_qp,6.51545393615607833591674415866925316_qp) ]
    complex(qp), parameter :: omega_r0(40) = [ &
        (-1.27231996377195237753613770865441848e-15_qp,-7.20694760668830688360812413607000123e-17_qp), &
        (-2.03331575768703171403048801811267100e-13_qp,-1.26371658649547574109576439956192177e-14_qp), &
        (-1.04166445542404301871627876013209797e-11_qp,-7.13543490564893646313042344629618922e-13_qp), &
        (-2.77111269597044347969315454489484869e-10_qp,-2.09737722006274367533631136498751986e-11_qp), &
        (-4.65754483186280624031936740937585126e-9_qp,-3.89932022411556048347260914463179171e-10_qp), &
        (-5.49236784043919981971536710282263994e-8_qp,-5.08738277392237427136261310300774582e-9_qp), &
        (-4.84661744796429419845265159682087934e-7_qp,-4.96528158630496949107647539463543081e-8_qp), &
        (-3.34137005903624628876100539597396435e-6_qp,-3.78420686864536580701697327619497611e-7_qp), &
        (-1.85568797172928313675980714616218507e-5_qp,-2.32202015633561412828157704854927517e-6_qp), &
        (-8.49203371171925372748659781911002859e-5_qp,-1.17316677583268999904411201645358157e-5_qp), &
        (-3.25785007257380023095977619517692063e-4_qp,-4.96020361496523521181929597683670409e-5_qp), &
        (-1.06164485292171939565400674836817278e-3_qp,-1.77502596378630301515318695428611079e-4_qp), &
        (-2.96690481195315581767607179105031357e-3_qp,-5.42838074551577628280845553455596408e-4_qp), &
        (-7.15629249696238128296905215800599888e-3_qp,-1.44088250518536359096525814323916892e-3_qp), &
        (-1.49889846817485185634146308330972855e-2_qp,-3.41749842750997835629039415602678236e-3_qp), &
        (-2.76466275333081927118280335216248124e-2_qp,-7.46073706700785134913796027867542597e-3_qp), &
        (-4.64398701450783739987214295422001577e-2_qp,-1.46000043433378204844283284078909417e-2_qp), &
        (-7.37887928082897670494001625120611655e-2_qp,-2.12021106484629436883979575643840774e-2_qp), &
        (-1.01600001821194664806653945118151244e-1_qp,-8.83237173774300694304400394656197545e-3_qp), &
        (-8.68006407938999295759412830655709481e-2_qp,2.27062091976252379227294785235126306e-2_qp), &
        (-2.94094111796764995443443202342798195e-2_qp,2.16866171085669458679300739725345444e-2_qp), &
        (3.45361434115092797288225912868461521e-2_qp,1.67947070460335465155880437600203175e-2_qp), &
        (4.95872784583141226842997081821400399e-2_qp,2.46526507720765970957855756292278085e-2_qp), &
        (3.85150456623067437602010157568074631e-2_qp,2.62689067941050668815800726864409797e-2_qp), &
        (2.23803816493175039018129457821125384e-2_qp,1.91627516556343684271323388966042441e-2_qp), &
        (1.13026110702312585166526011813425673e-2_qp,1.08237820751618470988369341651432522e-2_qp), &
        (5.14060894587954883809614570456260093e-3_qp,5.18232800445956665370487945637889724e-3_qp), &
        (2.07148741654949930787146487099905876e-3_qp,2.16331844822463089538449284387821338e-3_qp), &
        (7.25360703448878524365515003240441792e-4_qp,7.85036949225782502001689845085767320e-4_qp), &
        (2.17875239463116059863671639858302393e-4_qp,2.44834619252184886622279505063295977e-4_qp), &
        (5.55376829960006424708559635924251281e-5_qp,6.48112557677404080520709109803945312e-5_qp), &
        (1.18623727720224937554428909484314138e-5_qp,1.43643807188090045355043148208355955e-5_qp), &
        (2.08741425011224956408773862663226443e-6_qp,2.62086941916172484116842287799013390e-6_qp), &
        (2.95826101940444088051090727029892964e-7_qp,3.84985573717674001800442752295765645e-7_qp), &
        (3.27377256838024461470660241830072331e-8_qp,4.41656347719814199356590480012597607e-8_qp), &
        (2.70866656888307258471919339198168893e-9_qp,3.79050486150380874564970724503253535e-9_qp), &
        (1.57025250913725281434908191650340199e-10_qp,2.28230990506377374208946096998488069e-10_qp), &
        (5.73905561889220238163805339665494870e-12_qp,8.68348344429393994545836054665965784e-12_qp), &
        (1.08539144856406951949048200582976586e-13_qp,1.71655076461915788147922445664094953e-13_qp), &
        (6.53385774720888918632360514440162029e-16_qp,1.08944629016149569027892752011162075e-15_qp) ]
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! Euler-Maclaurin coefficients for chi_{8,5} at a multiple of 8.
! b(k) is the coefficient of x**(2*k-1) in sinh(x)/cosh(2*x).
    real(qp), parameter :: b(100) = [ &
        1.0_qp, -1.83333333333333333333333333333333333_qp, &
        3.00833333333333333333333333333333333_qp, -4.88313492063492063492063492063492063_qp, &
        7.91733079805996472663139329805996473_qp, -1.28352876733605900272566939233605900e+1_qp, &
        2.08078195147509383620494731605842717e+1_qp, -3.37323727102457054507319057583607848e+1_qp, &
        5.46848640106173616431018002757809792e+1_qp, -8.86517625854393428890244043368321020e+1_qp, &
        1.43716824310818950750445979744380933e+2_qp, -2.32984939982440830424266177221300047e+2_qp, &
        3.77700958238947642889506758276430104e+2_qp, -6.12305730426059941565817202978795246e+2_qp, &
        9.92632661724111939370891706428819276e+2_qp, -1.60919545932690763719503729653590326e+3_qp, &
        2.60872941841404430250458622507815383e+3_qp, -4.22911283962077452090391224933784076e+3_qp, &
        6.85597949867816103933757491531823540e+3_qp, -1.11144953253387648875703486616067803e+4_qp, &
        1.80181411512088590760214964784814521e+4_qp, -2.92099102156031378289019374121439472e+4_qp, &
        4.73533228341011778448863288583592856e+4_qp, -7.67663155031819510505100067346051103e+4_qp, &
        1.24448863210296633071319713198614412e+5_qp, -2.01748897974570209550867047357008991e+5_qp, &
        3.27062994261131121031932581571049987e+5_qp, -5.30214555266318895304462287973812245e+5_qp, &
        8.59551461183666341510019312804593762e+5_qp, -1.39345234317808038427397861995612119e+6_qp, &
        2.25897985215987451094390716936346380e+6_qp, -3.66212019912050679285409942752576335e+6_qp, &
        5.93680565144645496438713187686402505e+6_qp, -9.62438681054519983669555176258776249e+6_qp, &
        1.56024682156182991651979315914128167e+7_qp, -2.52937687575743969681598039499985217e+7_qp, &
        4.10047134286883386637236269299512403e+7_qp, -6.64743375921530376670672345974009790e+7_qp, &
        1.07764137066836722569959919096277004e+8_qp, -1.74700638748912359099452879623032328e+8_qp, &
        2.83214008017796146417215993355521948e+8_qp, -4.59129256263258325754779566203850139e+8_qp, &
        7.44312315030712900366413176456552024e+8_qp, -1.20663367613568681749678381318232092e+9_qp, &
        1.95612083662036869351059371209185082e+9_qp, -3.17114365622105242867715911458715607e+9_qp, &
        5.14086445997132305030431249222655851e+9_qp, -8.33405555246595228872038369109605449e+9_qp, &
        1.35106619698695603804028205330143285e+10_qp, -2.19026602012592434222389080197335043e+10_qp, &
        3.55072553041201692095300725627992978e+10_qp, -5.75621941648661049697148777083945701e+10_qp, &
        9.33163143333488369826186689422148342e+10_qp, -1.51278710742325662447886598447444835e+11_qp, &
        2.45243808516788387449716484748450058e+11_qp, -3.97574287358013379202415779238255032e+11_qp, &
        6.44523158093965469368819479260949315e+11_qp, -1.04486158820765080850636855261579916e+12_qp, &
        1.69386580575379349768618609871095454e+12_qp, -2.74599181392410481145848116775830030e+12_qp, &
        4.45163425374336694195377419849674309e+12_qp, -7.21671762771284708471360773750212375e+12_qp, &
        1.16993019528382331047378355735330119e+13_qp, -1.89661939464109364741910088319985969e+13_qp, &
        3.07468355174479590402060856918475211e+13_qp, -4.98448922861455704978922820698436665e+13_qp, &
        8.08054957593136118719889438839476372e+13_qp, -1.30996935602232967829249958065516064e+14_qp, &
        2.12364233099797462764420230228672562e+14_qp, -3.44271927375500867382431241803811611e+14_qp, &
        5.58112626824235131228518277125350361e+14_qp, -9.04778111289053719923239221663900616e+14_qp, &
        1.46677102671177173615658228237814066e+15_qp, -2.37783962493957991759742788063063606e+15_qp, &
        3.85480840496849194093846177416920262e+15_qp, -6.2491800048934355419591648209078118e+15_qp, &
        1.0130789038237328571847197791578413e+16_qp, -1.6423416585360429111179314871942928e+16_qp, &
        2.6624640126078719485875093005003337e+16_qp, -4.3162240826009232216235373214547736e+16_qp, &
        6.9971989266350242556375698504327654e+16_qp, -1.1343431638840896507186238574633418e+17_qp, &
        1.8389278723412847716923720425195582e+17_qp, -2.9811575785360765467758684128893781e+17_qp, &
        4.8328706317056127874845008206700467e+17_qp, -7.8347547647152855458274317628831306e+17_qp, &
        1.2701226020934372881001100904705313e+18_qp, -2.0590452066398890280930361118559717e+18_qp, &
        3.3379983601573683304060040312876999e+18_qp, -5.4113591175572328504044688261348269e+18_qp, &
        8.7725649744744841386187824695000784e+18_qp, -1.4221546668689109948642631930349523e+19_qp, &
        2.3055103067141220365830905425782918e+19_qp, -3.7375525308141446401377947542346599e+19_qp, &
        6.0590919415600680219113590723823962e+19_qp, -9.8226298770658651560926665074009277e+19_qp, &
        1.5923847769998467383781506397524799e+20_qp, -2.5814769667146328206464999277024536e+20_qp, &
        4.1849328290073341221074119496849563e+20_qp, -6.7843575631792037752814449946508071e+20_qp ]
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
contains

    function L_8_5(s) result(z)
        complex(qp), intent(in) :: s
        complex(qp) :: z, pair(2)
        pair=evaluate_L(s,.false.)
        z=pair(1)
    end function L_8_5

    function L_8_5_prime(s) result(pair)
        ! pair(1) = L(s,chi_{8,5}), pair(2) = L'(s,chi_{8,5}).
        complex(qp), intent(in) :: s
        complex(qp) :: pair(2)
        pair=evaluate_L(s,.true.)
    end function L_8_5_prime

    function evaluate_L(s,want_prime) result(f)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
        complex(qp), intent(in) :: s
        logical, intent(in) :: want_prime
        complex(qp) :: f(2), right(2)
        real(qp) :: nan
        logical :: invalid
        ! The height limit keeps floor(sqrt(4*|t|/pi)) in a signed 32-bit integer.
        invalid=.not.ieee_is_finite(s%re) .or. .not.ieee_is_finite(s%im)
        if (.not.invalid) invalid=abs(s%im)>max_height
        if (invalid) then
            nan=ieee_value(one,ieee_quiet_nan)
            f=cmplx(nan,nan,qp)
            return
        end if

        if (s%im==0 .and. s%re<=0 .and. mod(s%re,2.0_qp)==0) then
            ! L(-2k)=0 for k>=0. Only the derivative of the sine contributes.
            f=0
            if (.not.want_prime) return
            right=regular_L(1-s,.false.)
            f(2)=sqrt2*exp(real(ln_gamma_half_plane(1-s),qp)+s%re*lnpi4)*right(1)%re
            if (mod(s%re,4.0_qp)==-2) f(2)=-f(2)
            return
        end if
        f=regular_L(s,want_prime)
    end function evaluate_L

    function reflection_factor(s,want_prime) result(X)
        ! X(s)=(sqrt(8)/pi)*(pi/4)**s*Gamma(1-s)*sin(pi*s/2), Re(s)<1/2.
        complex(qp), intent(in) :: s
        logical, intent(in) :: want_prime
        complex(qp) :: X(2), log_factor, u, factor
        real(qp) :: d, k

        X(2)=0
        if (abs(s%im)<200) log_factor=lnpi4*s+ln_gamma_half_plane(1-s)
        if (abs(s%im)<26) then
            ! Reduce the argument about an even integer and avoid dividing by a small sine.
            k=anint(s%re/2)
            u=(pi/2)*cmplx(s%re-2*k,s%im,qp)
            factor=(2*sqrt2/pi)*exp(log_factor)
            if (mod(k,2.0_qp)/=0) factor=-factor
            X(1)=factor*sin(u)
            if (want_prime) X(2)=X(1)*(lnpi4-psi_half_plane(1-s))+factor*(pi/2)*cos(u)
            return
        end if

        ! The omitted exponential has modulus at most exp(-26*pi).
        d=sign(one,s%im)
        if (abs(s%im)<200) then
            X(1)=d*ii*(sqrt2/pi)*exp(log_factor-d*(pi/2)*ii*s)
        else if (s%im>0) then
            X(1)=X_upper(s)
        else
            X(1)=conjg(X_upper(conjg(s)))
        end if
        if (want_prime) X(2)=X(1)*(lnpi4-d*(pi/2)*ii-psi_half_plane(1-s))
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
            ! The Euler-Maclaurin cutoff is a multiple of 8.
            competing_length=1.6_qp*abs(z)+160
        else
            ! Estimate the cost of both quadrature corrections in equivalent direct-sum terms.
            n=floor(sqrt(4*t/pi))
            competing_length=n+800
        end if

        ! For the derivative, use the scale of its first term, log(3)*3**(-Re(z)).
        direct_length=huge(one)
        if (z%re>4) direct_length=merge(3,1,want_prime)*exp(merge(78,75,want_prime)/(z%re-1))

        if (direct_length<competing_length .and. direct_length<=real(huge(0)-2,qp)) then
            g=main_sums(z,max(3,ceiling(direct_length)),want_prime,.false.)
            f=g(1:2)
        else if (t<switch_height) then
            n=8*floor(abs(z)/5)+160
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
        ! The tail is n**(-s) times a series in (s)_{2k-1}/n**(2k-1).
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
            z=s+2*k
            w=(z-1)*z
            if (want_prime) dp=(w*dp+(2*z-1)*p)*inv_n2
            p=b(k)+w*p*inv_n2
        end do
        logn=log(real(n,qp))
        ! The first rising factorial is s. Include its derivative in f(2).
        w=exp(-s*logn)/n
        f(1)=w*s*p
        f(2)=0
        if (want_prime) f(2)=-logn*f(1)+w*(p+s*dp)
        g=main_sums(s,n-1,want_prime,.false.)
        f=f+g(1:2)
    end function euler_maclaurin

    function L_40(s,n,want_prime) result(f)
        ! Specialization to chi_{8,5} of the quadrature in A. Kuznetsov,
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
        complex(qp), parameter :: phase(0:7)=[one_c,-(one_c+ii)/sqrt2,(-one_c+ii)/sqrt2,ii, &
            ii,(-one_c+ii)/sqrt2,-(one_c+ii)/sqrt2,one_c]

        m=real(n,qp)+0.5_qp
        logm=log(m)
        g=main_sums(s,n,want_prime,.true.)

        X=X_upper(s)
        if (want_prime) dX=X*(lnpi4+ii*(pi/2)-psi_half_plane(s))

        r=mod(n,8)
        ! Absorb (-1)**(n/8)*phase(r) in w. Its reciprocal in the dual correction
        ! is the conjugate of the same phase.
        w=(-1)**(n/8)*phase(r)*exp(-s*logm)
        lp=log(1+(-1)**r*ii*lambda_r0/m)
        shift=(-1)**r*pi4*m*lambda_r0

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
        ! Write log(-4*i*s/(pi*e)) = q + log(z), with q integral and z near 1.
        ! The large phase -q*aint(t) is then exact in binary128. A single
        ! rounded phase of size t*log(t) would lose several additional bits.
        complex(qp), intent(in) :: s
        complex(qp) :: X, z, delta
        real(qp) :: q, whole
        q=anint(log(s%im)-lnpi4-1)
        whole=aint(s%im)
        z=(-ii*s)/(pi4*exp(q+1))
        delta=cmplx(s%re-0.5_qp,s%im-whole,qp)
        X=exp(-ii*(q*whole))*exp(0.5_qp+ii*(pi/4)-q*delta-(s-0.5_qp)*log(z)-stirling_tail(s))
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
            up(k)=chi(mod(primes(k),8))*exp(-s*logp(k))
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
            u=chi(mod(m,8))*exp(-s*lm)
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

end module L_chi_8_5_module
