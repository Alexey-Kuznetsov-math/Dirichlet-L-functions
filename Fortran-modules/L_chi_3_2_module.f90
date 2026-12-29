module L_chi_3_2_module
! provides functions for computing the Dirichlet L-function L(s,chi_{3,2}) and its derivative L'(s,chi_{3,2})
! for complex values of s (in quadruple precision)
! Here chi_{3,2} is a primitive Dirichlet character mod 3 (having values (chi(j),j=1,2,3)=(1,-1,0))
! When restricted to |Re(s)|<20, the accuracy (the scaled error |Value_computed-Value_exact|/max(1,|Value_exact|))
! is about 10^{-31} for |Im(s)|<100,  10^{-30} for |Im(s)|<1000, 10^{-29} for |Im(s)|<10 000, etc.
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
    public :: L_3_2, L_3_2_prime

    integer, parameter :: qp=selected_real_kind(33,4931)
    integer, parameter :: chi(0:2)=[0,1,-1] ! values of Dirichlet character chi_{3,2}
    real(qp), parameter :: one=1.0_qp, pi=4*atan(one), ln2pi=log(2*pi)
    real(qp), parameter :: two_pi_3=2*pi/3, ln2pi3=log(two_pi_3), sqrt3=sqrt(3.0_qp)
    complex(qp), parameter :: ii=(0.0_qp,one)
    real(qp), parameter :: switch_height=400.0_qp, max_height=9.0e18_qp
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
! 40-point quadrature for r = mod(n,3). For r=2, negate the nodes and weights for r=0.
    complex(qp), parameter :: lambda_r0(40) = [ &
        (3.9568906655899616530689405701346465e0_qp,-3.8042848156052851983026234588162739e0_qp), &
        (3.6223605023262136247969423827049268e0_qp,-3.4720928125939452620583906555112150e0_qp), &
        (3.3442693493402273845548651664243424e0_qp,-3.1962411746700383525231019219849555e0_qp), &
        (3.0951177578023881193487958953842741e0_qp,-2.9493552946930771423851644875647306e0_qp), &
        (2.8644172615574230816311211379960582e0_qp,-2.7209986000600802662784607972250471e0_qp), &
        (2.6467641832061320596218485555420652e0_qp,-2.5057993767443487408704542491152861e0_qp), &
        (2.4389135827439180503337834977611008e0_qp,-2.3005367384601282217034300877513669e0_qp), &
        (2.2387229246182819560795749486812728e0_qp,-2.1030879729707695858496600348933857e0_qp), &
        (2.0446831414090548046142569907651411e0_qp,-1.9119619568816161869828706784906477e0_qp), &
        (1.8556794959584068310853203555417591e0_qp,-1.7260652283114769076952203821216258e0_qp), &
        (1.6708529075332869804439296630906936e0_qp,-1.5445748537554921516582914459010753e0_qp), &
        (1.4895047582958635913212167535676348e0_qp,-1.3668606041976886776947636800510089e0_qp), &
        (1.3110197976906389390960383176238467e0_qp,-1.1924159819310398448530442460737145e0_qp), &
        (1.1348163714698282410376822479477965e0_qp,-1.0207538394588739615445563002901164e0_qp), &
        (9.6041024495103004354772495002709129e-1_qp,-8.5123575701962140502555424221223728e-1_qp), &
        (7.8779962605188606284366630488479835e-1_qp,-6.8296661782309867347409102675264110e-1_qp), &
        (6.1819072020357853330654563717105753e-1_qp,-5.1543168806125782578718036772952458e-1_qp), &
        (4.5341392533534496393770117290016116e-1_qp,-3.5064430170178287204375412751954289e-1_qp), &
        (2.9139362025778042581768206049749300e-1_qp,-1.9319980048555181689048185735338696e-1_qp), &
        (1.2527469069230979508472121301040761e-1_qp,-4.2721074212792758102670375999572171e-2_qp), &
        (-4.6891108412830063876478221638684106e-2_qp,1.0704605624821928584606911896857834e-1_qp), &
        (-2.2193689793990600297315798057105947e-1_qp,2.5929067423941226710402777952476030e-1_qp), &
        (-3.9751070082303411555198607059523453e-1_qp,4.1408676153260436311297932225894520e-1_qp), &
        (-5.7276260106546177564737545346117733e-1_qp,5.7123090622574100578077405791558220e-1_qp), &
        (-7.4767378860322323311022772583838787e-1_qp,7.3092366880443628808896897582050323e-1_qp), &
        (-9.2276187257367860897676156399591054e-1_qp,8.9355268371734832634574471728816657e-1_qp), &
        (-1.0988265001986810087423378083819896e0_qp,1.0593772562444813879251277622422850e0_qp), &
        (-1.2766398257191433739523656849154501e0_qp,1.2284615731907524626936653097572486e0_qp), &
        (-1.4567987058171570606369105492975350e0_qp,1.4008519313345945034743587196946341e0_qp), &
        (-1.6397980982671294424108606205904781e0_qp,1.5767525303453124133414388664883373e0_qp), &
        (-1.8261724564457476199787378988904695e0_qp,1.7565773802321591654315101983423502e0_qp), &
        (-2.0165938433279089231038461385521668e0_qp,1.9409385793660620534458547450716690e0_qp), &
        (-2.2119323098246901013371406096876747e0_qp,2.1306527400767258132198603686114574e0_qp), &
        (-2.4133260566865153004170033095685616e0_qp,2.3268001305643036555622259514741211e0_qp), &
        (-2.6223064016742192845291533082476137e0_qp,2.5308528218765729611957689937822562e0_qp), &
        (-2.8410339550124338869842309160137789e0_qp,2.7449130348633855913764805903426037e0_qp), &
        (-3.0727699228229233930035534140403521e0_qp,2.9721813703695291110953984443983931e0_qp), &
        (-3.3229369141630306606654913497583168e0_qp,3.2180072466717057382994358489873864e0_qp), &
        (-3.6020531895884320664652209755713205e0_qp,3.4927950348665282857441499027919294e0_qp), &
        (-3.9376884313901907938358160893044737e0_qp,3.8238467129105194597503154750833211e0_qp) ]
    complex(qp), parameter :: omega_r0(40) = [ &
        (1.2994739308516244949227987678444173e-17_qp,-1.0034669550473777322689409445839012e-16_qp), &
        (-1.8780279627170381705847225749955347e-15_qp,-1.9788457606713141269676071270377709e-14_qp), &
        (-3.3542659433875546368903682824105965e-13_qp,-1.1644432084039829778303313698306126e-12_qp), &
        (-1.6327371890051036513408088008159965e-11_qp,-3.4039531434047580249673877717348568e-11_qp), &
        (-4.1678146414681364653255701974824973e-10_qp,-6.0653433644085249846327465600102719e-10_qp), &
        (-6.8066830896191171823112361701814680e-9_qp,-7.3273776336571679960498274425494889e-9_qp), &
        (-7.8628695523023643806638248272576339e-8_qp,-6.3810311652013802373258267641521632e-8_qp), &
        (-6.8270988842163650392005665962988449e-7_qp,-4.1460390148197909569738971787420813e-7_qp), &
        (-4.6397991131142165553727555685670723e-6_qp,-2.0338707662030054145912472208386389e-6_qp), &
        (-2.5396645918568936969508587046593824e-5_qp,-7.3805200376677237218992833371476550e-6_qp), &
        (-1.1429728568289501907893578003720557e-4_qp,-1.7738055630666320756588402106255032e-5_qp), &
        (-4.2928841897634059097331301262945597e-4_qp,-1.1179462012755375994170137962429111e-5_qp), &
        (-1.3603227137968636750939029296018155e-3_qp,1.3708159588524425609099780210338665e-4_qp), &
        (-3.6726148405528623641217285829302183e-3_qp,8.3194559915844890000034209628084236e-4_qp), &
        (-8.5706658090340866853563310938525608e-3_qp,2.9952319218250476392676291299162077e-3_qp), &
        (-1.7702306639198832143155744898913109e-2_qp,8.3455938123697397842117466739839753e-3_qp), &
        (-3.2802458836924037599255392912444451e-2_qp,2.0597708980471725187102262125933721e-2_qp), &
        (-5.0403440048176797915187512939327474e-2_qp,4.7815258244511423602877224248058152e-2_qp), &
        (-5.0074094657642145099000312883585884e-2_qp,8.9066722483067500250756169415143146e-2_qp), &
        (-2.4647689992514938647448178737307852e-2_qp,1.1116654765767565616449507842736177e-1_qp), &
        (-4.2562524643635803106411810349482304e-3_qp,1.0183004466576475221010620977045819e-1_qp), &
        (1.0060774443402611062665868953938262e-3_qp,7.9812311502069134468771582253311608e-2_qp), &
        (-1.0224511131561023050208382625729038e-3_qp,5.6186230017302260562070793495509610e-2_qp), &
        (-3.7239019091735867287133467837640236e-3_qp,3.5113981538339954878038468481540234e-2_qp), &
        (-4.4318931194525133988247696539154029e-3_qp,1.9003914935510193447321883118837499e-2_qp), &
        (-3.3983807964557697677313079302004418e-3_qp,8.7449141318602598442131821489148563e-3_qp), &
        (-1.9298786328937332383459095794763871e-3_qp,3.3994050688900717098562908240788292e-3_qp), &
        (-8.6417437669221157757776065329342652e-4_qp,1.1155588892793534496348336558063540e-3_qp), &
        (-3.1543329396308196636099854646923131e-4_qp,3.0756732873310675408856915654793925e-4_qp), &
        (-9.5125429684521876166409844009256617e-5_qp,7.0199205781510328955335747414754655e-5_qp), &
        (-2.3696449750746678796123182844798124e-5_qp,1.2902431031721616570828046311122840e-5_qp), &
        (-4.8319245676135902162395890679582293e-6_qp,1.8185842665759403363047644443204981e-6_qp), &
        (-7.9388529674841025289463724067951038e-7_qp,1.7667292174537071789305819976893642e-7_qp), &
        (-1.0273084651251738993567146685883779e-7_qp,7.6957940966499491551141492989643596e-9_qp), &
        (-1.0137559053180476973274571507906660e-8_qp,-7.4869557920197211381232418324365357e-10_qp), &
        (-7.2797463142946828468678806014434849e-10_qp,-1.6895590819071986789303181790541580e-10_qp), &
        (-3.5419034979322619026851018653771726e-11_qp,-1.4582180595817027654645424440528949e-11_qp), &
        (-1.0374525370016515162345123659688097e-12_qp,-6.5775127930333493546830484407522062e-13_qp), &
        (-1.4608049691497192166922172548174022e-14_qp,-1.3852555935396218547187790911551711e-14_qp), &
        (-5.6085082257741110844384039583591542e-17_qp,-8.5651496389912384600465717425964777e-17_qp) ]
! For r=1, the other 20 nodes are -lambda_r1 with weights -omega_r1.
    complex(qp), parameter :: lambda_r1(20) = [ &
        (3.9777144281189708460510317900591767e0_qp,-3.8418558458614943434335096722404142e0_qp), &
        (3.6435893480239557367947431997344508e0_qp,-3.5109732097434390954384925452096527e0_qp), &
        (3.3658529183590691354889076978479318e0_qp,-3.2362988944647363127991074484941702e0_qp), &
        (3.1170350891541298856504187215673097e0_qp,-2.9905461945226223736804837066189463e0_qp), &
        (2.8866595182986015545504604050395176e0_qp,-2.7633136370447948250042734246450093e0_qp), &
        (2.6693303075946873050217410423193577e0_qp,-2.5492498923708318753905439815885529e0_qp), &
        (2.4618090339142364718996570588312530e0_qp,-2.3451497720400488938049044898064153e0_qp), &
        (2.2619584682793315309820521051824881e0_qp,-2.1489057981498694092383726215213781e0_qp), &
        (2.0682716853211387770478569386018200e0_qp,-1.9590424247176798667455107100092809e0_qp), &
        (1.8796311727450873946739906288877025e0_qp,-1.7744778213861253993825031505516704e0_qp), &
        (1.6951751166319572220234051544061604e0_qp,-1.5943860978703724738061279833758284e0_qp), &
        (1.5142254209855460571788218881265101e0_qp,-1.4181083385532383596785346259841936e0_qp), &
        (1.3362618847261807953573749001905277e0_qp,-1.2450948867363913796345026044990918e0_qp), &
        (1.1609365068216580130908975189310261e0_qp,-1.0748811878452707263755996500110337e0_qp), &
        (9.8812393735748695895654815820287289e-1_qp,-9.0711283491901822431722064899200535e-1_qp), &
        (8.1800738278105864686380430126359880e-1_qp,-7.4165885280339945105831721313367977e-1_qp), &
        (6.5117426466969106519060078092616468e-1_qp,-5.7893290126773331099910554562608122e-1_qp), &
        (4.8841380155344663561144159125051590e-1_qp,-4.2069562279325490367960140764286005e-1_qp), &
        (3.2887488688906153736816721572814077e-1_qp,-2.7090198723929670566840054507426202e-1_qp), &
        (1.6722590798528620575645964650210257e-1_qp,-1.3219730366548288328331043081093411e-1_qp) ]
    complex(qp), parameter :: omega_r1(20) = [ &
        (-1.7916978986817181557939558914562466e-17_qp,5.8493118222580728961757292982310757e-17_qp), &
        (-8.6771238753792355339691438052053605e-16_qp,1.2318854955542166568282140024968945e-14_qp), &
        (9.1349478738240587043286189764961746e-14_qp,7.6544206503188752762016015949903163e-13_qp), &
        (6.9915612394736310844267387660313157e-12_qp,2.3534644096258408845989754346031216e-11_qp), &
        (2.1122540360369411260007887549643479e-10_qp,4.4083172814729612928953307683686366e-10_qp), &
        (3.8108611463397055821042091186424570e-9_qp,5.6099279040850501817934871857833673e-9_qp), &
        (4.7294002797284645613897119120903520e-8_qp,5.1723990507472059031565404173677067e-8_qp), &
        (4.3495268053235498393451384981402301e-7_qp,3.5929627715321748642554167891585459e-7_qp), &
        (3.1051213678336514038797164048921082e-6_qp,1.9205227427627613570116406706906104e-6_qp), &
        (1.7758234760014985202266691298515967e-5_qp,7.9249510653722520832181175832605707e-6_qp), &
        (8.3220274466550769875439774015976220e-5_qp,2.4603931241859628943009320238200703e-5_qp), &
        (3.2508825259467284837201746521232830e-4_qp,5.1419452791238376788471127576651646e-5_qp), &
        (1.0733061228118414717034530168942398e-3_qp,2.9824859935581327059206542812755341e-5_qp), &
        (3.0303561649195914088279484627514794e-3_qp,-3.0677307447155374271734645984209909e-4_qp), &
        (7.3831432461712046878404712122938099e-3_qp,-1.7505877344599201471305504378635203e-3_qp), &
        (1.5548039908015393381544757724316102e-2_qp,-6.1620796536175918474121269760919860e-3_qp), &
        (2.7672957263586667613120881085705593e-2_qp,-1.7145749993415280050898287771257954e-2_qp), &
        (3.7699531783748296459022276820542659e-2_qp,-3.8736079089346885420989550145725786e-2_qp), &
        (2.9135811801914057726649418231834390e-2_qp,-6.1300102831555560039012289950369450e-2_qp), &
        (6.0238073281332387659014836680219855e-3_qp,-4.8995181552549295861868230086196691e-2_qp) ]
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! Euler-Maclaurin coefficients for chi_{3,2} at a multiple of 3.
    real(qp), parameter :: b(45) = [ &
        one/3, -one/9, one/36, -7.0_qp/1080, 809.0_qp/544320, -1847.0_qp/5443200, &
        7.7384571018830278089537348796608056e-5_qp, -1.7643181843468439588369041631828228e-5_qp, &
        4.0222552115257692859103793848061926e-6_qp, -9.1696947952511198900289515959652327e-7_qp, &
        2.0904427335578307051384767056986418e-7_qp, -4.7656396765883366912675729290501426e-8_qp, &
        1.0864356660357470317158154559886515e-8_qp, -2.4767763771251175799115889739337990e-9_qp, &
        5.6463730998747747511476660187835499e-10_qp, -1.2872187147707518655153168310807052e-10_qp, &
        2.9345067862355451072459571966162287e-11_qp, -6.6898732728109099786126447177762009e-12_qp, &
        1.5251082264747830716251081639544381e-12_qp, -3.4768298405235330474377033260982156e-13_qp, &
        7.9262215822198221658437272427741014e-14_qp, -1.8069618431750165070528334869954254e-14_qp, &
        4.1193790368085935586684852312061805e-15_qp, -9.3910580973200000511949588421792257e-16_qp, &
        2.1409045246674628541104231244038536e-16_qp, -4.8806770613522433351789735439727049e-17_qp, &
        1.1126609478724865981790796139262835e-17_qp, -2.5365627951985313616457267297912201e-18_qp, &
        5.7826697578342203548221286818509835e-19_qp, -1.3182906250721563481825294959191871e-19_qp, &
        3.0053422466304345890280631037533460e-20_qp, -6.8513587577756603457799709791455338e-21_qp, &
        1.5619225025162854591406724192349977e-21_qp, -3.5607563260324276257766407990509136e-22_qp, &
        8.1175510263498197968298145716572278e-23_qp, -1.8505797261003844863754076327363283e-23_qp, &
        4.2188158861425942762827040763479682e-24_qp, -9.6177469309439794469751575230456171e-25_qp, &
        2.1925833817853372270152389894304744e-25_qp, -4.9984907282327282187600658225152121e-26_qp, &
        1.1395192432720295641458556918825759e-26_qp, -2.5977923665097192435475883341715071e-27_qp, &
        5.9222564422153761179673354856420829e-28_qp, -1.3501125732571246216669072646227873e-28_qp, &
        3.0778875893883224553763806069008328e-29_qp ]
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
contains

    function L_3_2(s) result(z)
        complex(qp), intent(in) :: s
        complex(qp) :: z, pair(2)
        pair=evaluate_L(s,.false.)
        z=pair(1)
    end function L_3_2

    function L_3_2_prime(s) result(pair)
        ! pair(1) = L(s,chi_{3,2}), pair(2) = L'(s,chi_{3,2}).
        complex(qp), intent(in) :: s
        complex(qp) :: pair(2)
        pair=evaluate_L(s,.true.)
    end function L_3_2_prime

    function evaluate_L(s,want_prime) result(f)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
        complex(qp), intent(in) :: s
        logical, intent(in) :: want_prime
        complex(qp) :: f(2), right(2)
        real(qp) :: nan
        logical :: invalid
        ! The height limit keeps floor(sqrt(3*|t|/(2*pi))) in a signed 32-bit integer.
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
            f(2)=(sqrt3/2)*exp(real(ln_gamma_half_plane(1-s),qp)+s%re*ln2pi3)*right(1)%re
            if (mod(s%re,4.0_qp)==-3) f(2)=-f(2)
            return
        end if
        f=regular_L(s,want_prime)
    end function evaluate_L

    function reflection_factor(s,want_prime) result(X)
        ! X(s)=(sqrt(3)/pi)*(2*pi/3)**s*Gamma(1-s)*cos(pi*s/2), Re(s)<1/2.
        complex(qp), intent(in) :: s
        logical, intent(in) :: want_prime
        complex(qp) :: X(2), log_factor, u, factor
        real(qp) :: d, k

        X(2)=0
        if (abs(s%im)<200) log_factor=ln2pi3*s+ln_gamma_half_plane(1-s)
        if (abs(s%im)<26) then
            ! Reduce the argument about an odd integer and avoid dividing by a small cosine.
            k=anint((s%re+1)/2)
            u=(pi/2)*cmplx(s%re-(2*k-1),s%im,qp)
            factor=(sqrt3/pi)*exp(log_factor)
            if (mod(k,2.0_qp)/=0) factor=-factor
            X(1)=factor*sin(u)
            if (want_prime) X(2)=X(1)*(ln2pi3-psi_half_plane(1-s))+factor*(pi/2)*cos(u)
            return
        end if

        ! The omitted exponential has modulus at most exp(-26*pi).
        d=sign(one,s%im)
        if (abs(s%im)<200) then
            X(1)=(sqrt3/(2*pi))*exp(log_factor-d*(pi/2)*ii*s)
        else if (s%im>0) then
            X(1)=X_upper(s)
        else
            X(1)=conjg(X_upper(conjg(s)))
        end if
        if (want_prime) X(2)=X(1)*(ln2pi3-d*(pi/2)*ii-psi_half_plane(1-s))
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
            ! The Euler-Maclaurin cutoff is a multiple of 3.
            competing_length=abs(z)+48
        else
            ! Estimate the extra work for two corrections and a shared M**(-s).
            n=floor(sqrt(3*t/(2*pi)))
            competing_length=n+960
        end if

        ! For the derivative, use the scale of its first term, log(2)*2**(-Re(z)).
        direct_length=huge(one)
        if (z%re>4) direct_length=merge(2,1,want_prime)*exp(merge(78,75,want_prime)/(z%re-1))

        if (direct_length<competing_length .and. direct_length<=real(huge(0)-2,qp)) then
            g=main_sums(z,max(2,ceiling(direct_length)),want_prime,.false.)
            f=g(1:2)
        else if (t<switch_height) then
            n=3*floor(abs(z)/3)+48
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
        integer :: k
        real(qp) :: inv_n2, logn

        inv_n2=one/real(n,qp)**2
        ! In each step p <- b(k) + w*p/n**2, with dw/ds = 2*z-1.
        p=b(size(b))
        dp=0
        do k=size(b)-1,1,-1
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
        ! Specialization to chi_{3,2} of the quadrature in A. Kuznetsov,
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

        m=real(n,qp)+0.5_qp
        logm=log(m)
        g=main_sums(s,n,want_prime,.true.)

        X=X_upper(s)
        if (want_prime) dX=X*(ln2pi3+ii*(pi/2)-psi_half_plane(s))

        r=mod(n,3)
        w=(-1)**(n/3)*exp(-s*logm)
        select case (r)
        case (0)
            lp=log(1+ii*lambda_r0/m)
            shift=two_pi_3*m*lambda_r0
        case (1)
            lp(1:20)=log(1+ii*lambda_r1/m)
            lp(21:40)=log(1-ii*lambda_r1/m)
            shift(1:20)=two_pi_3*m*lambda_r1
            shift(21:40)=-shift(1:20)
        case (2)
            lp=log(1-ii*lambda_r0/m)
            shift=-two_pi_3*m*lambda_r0
            w=-w
        end select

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

            ep=exp(-shift-z*lp)
            if (r==1) then
                ep(1:20)=omega_r1*ep(1:20)
                ep(21:40)=-omega_r1*ep(21:40)
            else
                ep=omega_r0*ep
            end if
            p(1)=sum(ep)
            p(2)=0
            if (want_prime) p(2)=-sum(lp*ep)
        end function correction

    end function L_40

    function X_upper(s) result(X)
        ! In the quadrature region, combine Stirling's formula with log(X)
        ! so the two real terms of size pi*t/2 cancel before evaluation.
        ! Write log(-3*i*s/(2*pi*e)) = q + log(z), with q integral and z near 1.
        ! The large phase -q*aint(t) is then exact in binary128. A single
        ! rounded phase of size t*log(t) would lose several additional bits.
        complex(qp), intent(in) :: s
        complex(qp) :: X, z, delta
        real(qp) :: q, whole
        q=anint(log(s%im)-ln2pi3-1)
        whole=aint(s%im)
        z=(-ii*s)/(two_pi_3*exp(q+1))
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
        integer, parameter :: num_primes=size(primes), max_power=bit_size(0)-2
        real(qp), parameter :: ln2=log(2.0_qp), logp(num_primes)=log(real(primes,qp))
        complex(qp) :: up(num_primes), vp(num_primes), u, v, u2

        ! Group odd n by the largest a such that 2**a * n <= x.
        ! Both sums use chi(n) and the derivative weights are log(n).
        complex(qp) :: terms(0:max_power,2), weighted(0:max_power,2)
        integer :: k, m, amax
        real(qp) :: lm
        logical :: compute_dual

        f=0
        if (x<1) return
        compute_dual=want_dual .and. s%re/=0.5_qp
        amax=bit_size(x)-1-leadz(x)
        terms=0
        if (want_prime) weighted=0

        ! Generate odd products by largest prime. combine supplies n=1.
        do k=1,num_primes
            if (primes(k)>x) exit
            up(k)=chi(mod(primes(k),3))*exp(-s*logp(k))
            if (compute_dual) vp(k)=1/(primes(k)*up(k))
            call add_odd(x/primes(k),k,up(k),vp(k),logp(k))
        end do

        ! Remaining odd parts start with m>1 having no listed prime factor.
        ! Trial division may stop at sqrt(m) since the primes are consecutive.
        cofactors: do m=primes(num_primes)+2,x,2
            if (mod(m,3)==0) cycle cofactors
            do k=1,num_primes
                if (primes(k)**2>m) exit
                if (mod(m,primes(k))==0) cycle cofactors
            end do
            lm=log(real(m,qp))
            u=chi(mod(m,3))*exp(-s*lm)
            if (compute_dual) v=1/(m*u)
            call add_odd(x/m,num_primes,u,v,lm)
        end do cofactors

        ! Differentiate n**(-s) with a minus sign. On the critical line
        ! the dual sum and its derivative follow by conjugation.
        u2=-exp(-ln2*s)
        call combine(u2,1,f(1),f(2))
        f(2)=-f(2)
        if (compute_dual) then
            call combine(1/(2*u2),2,f(3),f(4))
        else if (want_dual) then
            f(3)=conjg(f(1))
            f(4)=-conjg(f(2))
        end if

    contains

        recursive subroutine add_odd(q,last,term,dual,logn)
            ! q=floor(x/n). For a new factor p, floor(x/(n*p)) equals q/p
            ! in integer arithmetic. Each step divides q by at least 5.
            integer, intent(in) :: q,last
            complex(qp), intent(in) :: term,dual
            real(qp), intent(in) :: logn
            complex(qp) :: next_dual
            real(qp) :: next_log
            integer :: a,j

            a=bit_size(q)-1-leadz(q)
            terms(a,1)=terms(a,1)+term
            if (want_prime) weighted(a,1)=weighted(a,1)+logn*term
            if (compute_dual) then
                terms(a,2)=terms(a,2)+dual
                if (want_prime) weighted(a,2)=weighted(a,2)+logn*dual
            end if
            if (q<5) return ! No further odd prime factor is possible.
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
                    log_total=log_tail+r*(log_total+ln2*total)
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

end module L_chi_3_2_module
