module L_chi_8_3_module
! provides functions for computing the Dirichlet L-function L(s,chi_{8,3}) and its derivative L'(s,chi_{8,3})
! for complex values of s (in quadruple precision)
! Here chi_{8,3} is a primitive Dirichlet character mod 8 (having values (chi(j),j=1,2,3,4,5,6,7,8)=(1,0,1,0,-1,0,-1,0))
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
    public :: L_8_3, L_8_3_prime

    integer, parameter :: qp=selected_real_kind(33,4931)
    integer, parameter :: chi(0:7)=[0,1,0,1,0,-1,0,-1] ! values of Dirichlet character chi_{8,3}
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
        (6.46646557626545527494270677303534814_qp,-5.84447466158989165943202346444906328_qp), &
        (5.91933945829756270641766267427921629_qp,-5.31430351216862286956625393044007811_qp), &
        (5.46454222230464413303185747059891636_qp,-4.87498720784780449465801844413171582_qp), &
        (5.05709881355597252652182833099984269_qp,-4.48263025036453598469116921498983665_qp), &
        (4.67985878686362119197520291535829411_qp,-4.12051411499898903215218357424798507_qp), &
        (4.32398984432030946039062802489672345_qp,-3.78005467041387523773736127094107906_qp), &
        (3.98419163662478559957589107671429070_qp,-3.45612828295244596426620216964933036_qp), &
        (3.65696708412632375195761882277541655_qp,-3.14538342782479725667263027806861997_qp), &
        (3.33985479783383626307544841692437323_qp,-2.84549113592198692682202443911645859_qp), &
        (3.03104027737480180726022341157261078_qp,-2.55476711984877534955921072580249259_qp), &
        (2.72913795645448011492818450037662974_qp,-2.27196598932324705046027436244654121_qp), &
        (2.43305397936879224287387359794348243_qp,-1.99616162418537278942200964109238151_qp), &
        (2.14188830903404138203825405080624378_qp,-1.72666171542614661809368641675481105_qp), &
        (1.85487653556531085895314735144068489_qp,-1.46291262635793956115779301746676031_qp), &
        (1.57143093890522419103432071139501854_qp,-1.20437793213223368237889852900646343_qp), &
        (1.29139266086078036030180098935680404_qp,-9.50475897900305596019780103504052657e-1_qp), &
        (1.01556774255371680730020675758484301_qp,-7.00880340548212258029698664339922056e-1_qp), &
        (7.46236743621471746690714985935999811e-1_qp,-4.56943381221890079659742898891901662e-1_qp), &
        (4.84921241839240911530366559611992099e-1_qp,-2.25081295315830123134792356829097738e-1_qp), &
        (2.22471826200400724194311959005207672e-1_qp,-1.35785819478522993088729318116483222e-2_qp), &
        (-5.46149965168018809009780138969969006e-2_qp,1.86784059611887507510672142545285776e-1_qp), &
        (-3.41220220361988323242347863151539215e-1_qp,3.91416832507218113529394277438654923e-1_qp), &
        (-6.27899526929237907800316588181254392e-1_qp,6.04980927919943412999501948367506651e-1_qp), &
        (-9.11991807559438723624685766703229739e-1_qp,8.28782857290954337922824876239347732e-1_qp), &
        (-1.19530200289524564426481508015769952_qp,1.06304012432808958209470690454301060_qp), &
        (-1.48023576642682263288953184298607386_qp,1.30645819985322211989150384944360630_qp), &
        (-1.76808566537747390091570783614059531_qp,1.55747421434329108362105599470392571_qp), &
        (-2.05941118148317867322669526678365081_qp,1.81521797198491596952041305866450828_qp), &
        (-2.35468462725974293245792303506654038_qp,2.07953041397801442861978952722980073_qp), &
        (-2.65456230888782885827920067221463455_qp,2.35070915042583337306882076113138085_qp), &
        (-2.95993521954124128632460733947729743_qp,2.62934752659874238324218477322348025_qp), &
        (-3.27194127850578599320642361662069809_qp,2.91630360135040716558217348610473335_qp), &
        (-3.59201804959629735896430620857219464_qp,3.21275669640697673857544227834327070_qp), &
        (-3.92202340479414922947681320066033482_qp,3.52032961165657392167740296821213711_qp), &
        (-4.26445404527352145155168715972434863_qp,3.84129790600298996221618391141440345_qp), &
        (-4.62283943661973113165652346029384766_qp,4.17896614167998603014478380894552259_qp), &
        (-5.00251461799260353722345616923675787_qp,4.53841234999016289021429743571600126_qp), &
        (-5.41235593471745272553506374088585491_qp,4.92816801748232690754132411630773759_qp), &
        (-5.86958451551578973550495589103200504_qp,5.36487306062347631008672252125943531_qp), &
        (-6.41934324950132246082546020462966512_qp,5.89224455562849625915974453542099741_qp) ]
    complex(qp), parameter :: omega_r0(40) = [ &
        (-2.02698096344347728793644327938951880e-18_qp,8.31517245650739860862468381396558534e-19_qp), &
        (-3.68520203095523140533237393071482049e-16_qp,4.48098749491125112274544898282610455e-16_qp), &
        (-1.23512982128118900451290184343262157e-14_qp,4.37739227786376224476294124229218698e-14_qp), &
        (1.74279525378587054311847940975670778e-13_qp,1.77162774294340377893343091376513484e-12_qp), &
        (1.85470987289572800101345010669360649e-11_qp,3.87726794972790055320917928559666963e-11_qp), &
        (5.02588147416601507871595618539721474e-10_qp,5.10834563393776080753996001446162262e-10_qp), &
        (7.86609638151867570963959617926741755e-9_qp,4.04240137605465264617231620508720711e-9_qp), &
        (8.34872270791913881142620916597413174e-8_qp,1.38939126036398207195840070075537000e-8_qp), &
        (6.43008120986754801814994183381218344e-7_qp,-8.94337663868809882151723101865482143e-8_qp), &
        (3.70722481974908777237680415144316065e-6_qp,-1.72918151299071446049444605626887861e-6_qp), &
        (1.60585349481614812773573790935401975e-5_qp,-1.44086808450738545489437756149087536e-5_qp), &
        (5.02532119360368294816102799704626481e-5_qp,-8.25523497739805867982944422580369819e-5_qp), &
        (9.40674288585367841010601685397430348e-5_qp,-3.59839242565421382926595337836477979e-4_qp), &
        (-4.17434608473474226141899546487713276e-5_qp,-1.24100787215941392661731820095304569e-3_qp), &
        (-1.14343835075021977243663335672101455e-3_qp,-3.44788821536207688227554587755892523e-3_qp), &
        (-5.36930040609722582552763947182777083e-3_qp,-7.75647991712484511684086967621637075e-3_qp), &
        (-1.73300100657840294843251343935401251e-2_qp,-1.37003918982051252547798173786536318e-2_qp), &
        (-4.43552804366192210080081496638971480e-2_qp,-1.48397959900967368297959396567735895e-2_qp), &
        (-8.29505871296298716501098227014229437e-2_qp,1.06620191083658975671595098266570795e-2_qp), &
        (-8.76576189054688432385539132117536279e-2_qp,6.29185408787000270742342190845869231e-2_qp), &
        (-5.71367191193358482293716896794001022e-2_qp,7.88812692909348095625400859806543832e-2_qp), &
        (-3.85696137856365140947734433552706686e-2_qp,5.90514616266247493651926177848209951e-2_qp), &
        (-2.95019079653368876609747226931843089e-2_qp,3.25239658521965599218042714529486857e-2_qp), &
        (-1.97148968040723970096636361416985167e-2_qp,1.24335211089313617947932697950375674e-2_qp), &
        (-1.01801262935980201087362796067754422e-2_qp,2.60600401793742461202209292921651698e-3_qp), &
        (-4.07375842007128144696258126745280036e-3_qp,-2.60337772360409602927578500903395700e-4_qp), &
        (-1.28975414510011180493801717609955149e-3_qp,-5.01979949291055385659642877397110913e-4_qp), &
        (-3.20724216373152521176921629668361593e-4_qp,-2.56081514955662879672251157133348803e-4_qp), &
        (-5.93569264815666235992103645861725100e-5_qp,-8.76073368718183746664295963672560938e-5_qp), &
        (-6.78106981157009146686609962094120224e-6_qp,-2.24879381412375816963494803276476268e-5_qp), &
        (5.36574674284654528311385002985650886e-8_qp,-4.43203448979346008805657150102787225e-6_qp), &
        (2.20679544977314723003125035030943018e-7_qp,-6.64773758552103354788635867458409538e-7_qp), &
        (5.38567301179100770628455224779174267e-8_qp,-7.32987719247207304472376088970846231e-8_qp), &
        (7.72115652127141377203793196071046095e-9_qp,-5.48270896664505797306657541270428112e-9_qp), &
        (7.32993119462042012140610109088994418e-10_qp,-2.17897120846650451927475087317430766e-10_qp), &
        (4.56545076381081521821944407000288618e-11_qp,2.36258766226525658880061802770399206e-12_qp), &
        (1.73165717017824648339444021218535498e-12_qp,7.51361731986016120566987976213127174e-13_qp), &
        (3.37711917129944863957447164193590426e-14_qp,3.42290469541199804116443819412625252e-14_qp), &
        (2.12753212738129943447395092603659799e-16_qp,5.73319124449673525947798321809355536e-16_qp), &
        (-3.41998682654206153842689328217287065e-19_qp,2.27636996305118831579286776728190731e-18_qp) ]
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! Euler-Maclaurin coefficients for chi_{8,3} at a multiple of 8.
! b(k) is the coefficient of x**(2*k-2) in cosh(x)/cosh(2*x).
    real(qp), parameter :: b(100) = [ &
        1.0_qp, -1.50_qp, 2.3750_qp, -3.83750_qp, &
        6.21867559523809523809523809523809524_qp, -1.00808870701058201058201058201058201e+1_qp, &
        1.63424368874759499759499759499759500e+1_qp, -2.64933460347866969890779414588938398e+1_qp, &
        4.29493922029724012300897221532142167e+1_qp, -6.96269315964229921186401695271910024e+1_qp, &
        1.12874929877418414775484377508910519e+2_qp, -1.82985943964065336582737059254125115e+2_qp, &
        2.96645638914792615948319480754671861e+2_qp, -4.80903796114444648786076316652415197e+2_qp, &
        7.79611869446453249555497583253383405e+2_qp, -1.26385915830286921808865795838334540e+3_qp, &
        2.04889129402328435760488244302906990e+3_qp, -3.32153745703872376315478678943323056e+3_qp, &
        5.38467370655238608696769231858868283e+3_qp, -8.72930421561059067754574295575308368e+3_qp, &
        1.41514149679954228911148284481670147e+4_qp, -2.29414098363390678271652652846321124e+4_qp, &
        3.71912127846695169506249941360091833e+4_qp, -6.02921232069881673419916682329434107e+4_qp, &
        9.77419086022672486158230959203850321e+4_qp, -1.58453213936686621762591484106464684e+5_qp, &
        2.56874675007962558967533679740232391e+5_qp, -4.16429537912761714868531841015000797e+5_qp, &
        6.75090138959244625502019320415979389e+5_qp, -1.09441491111393519400122667972454864e+6_qp, &
        1.77419862703820474690264565537685975e+6_qp, -2.87622247852994373348644394872889478e+6_qp, &
        4.66275625509363739257597951540641454e+6_qp, -7.55897572482882524914703751204758641e+6_qp, &
        1.22541498810136746916604581744646311e+7_qp, -1.98656795275986893511328375967194275e+7_qp, &
        3.22050266175305067245171801725051884e+7_qp, -5.22088226579389521074064150475788510e+7_qp, &
        8.46377553324044442417917945819950007e+7_qp, -1.37209560817756858644238061691695970e+8_qp, &
        2.22435761745607293450709768780159489e+8_qp, -3.60599274631199480239187046419537163e+8_qp, &
        5.84581525219224871963259010429045708e+8_qp, -9.47687873130479880110749755093661309e+8_qp, &
        1.53633371246511762018466814350819438e+9_qp, -2.49061040346548378512321289223892521e+9_qp, &
        4.03762550513669204596739311888014515e+9_qp, -6.54555192455906533917724017940961675e+9_qp, &
        1.06112490974193038340992077463689540e+10_qp, -1.72023090955873953436729679798254842e+10_qp, &
        2.78873331031402858281283499024777566e+10_qp, -4.52092415782131547527737253643618003e+10_qp, &
        7.32904618924311575956883240938420734e+10_qp, -1.18814021578156409499702065930319692e+11_qp, &
        1.92614036793681091301443935278510411e+11_qp, -3.12254115105033059812093175370383801e+11_qp, &
        5.06207304634123700720297500057823048e+11_qp, -8.20632372382829879561832158889377486e+11_qp, &
        1.33035909288076834457668986307003625e+12_qp, -2.15669692736041954500153021435537020e+12_qp, &
        3.49630536700721077882289690740254064e+12_qp, -5.66799677056366021394198598825265576e+12_qp, &
        9.18861026679132870146563828986126194e+12_qp, -1.48960138921509516737831215755732760e+13_qp, &
        2.41485081456870592807175569207854055e+13_qp, -3.91480868562823696017348433764496097e+13_qp, &
        6.34644879617852086023497535880402887e+13_qp, -1.02884752632687582251070088592952687e+14_qp, &
        1.66790478647888528395577223771956340e+14_qp, -2.70390539470018088030586489555742690e+14_qp, &
        4.38340632076679716053390573084704036e+14_qp, -7.10611066888634884545113254173556845e+14_qp, &
        1.15199927050401511721252140279702365e+15_qp, -1.86755087428122339274208425110605972e+15_qp, &
        3.02755944151130072774034129676079986e+15_qp, -4.9080944985833613148425206002007356e+15_qp, &
        7.9567031043985995966764953918653155e+15_qp, -1.2898921222853272876777267915970325e+16_qp, &
        2.0910943456140232889833884813801603e+16_qp, -3.3899544672866013259193115155478283e+16_qp, &
        5.4955871859057447072737966144332601e+16_qp, -8.9091103757701472961153078294907271e+16_qp, &
        1.4442905735572223431142307959913831e+17_qp, -2.3413956869806187893522309395475249e+17_qp, &
        3.7957277180790541032422031445746529e+17_qp, -6.1534020028767925232026520734534312e+17_qp, &
        9.9755195897377368163620949080604072e+17_qp, -1.6171703236472882819893789350088483e+18_qp, &
        2.6216577814912912833596465209138171e+18_qp, -4.2500715124134872620673399614999478e+18_qp, &
        6.8899564192370428529422657655780991e+18_qp, -1.1169576634259526255359666908296723e+19_qp, &
        1.8107435605871591878951896843413066e+19_qp, -2.9354668933029140302523369997683718e+19_qp, &
        4.7587996827575566285431466911574271e+19_qp, -7.7146754651804339642210031388853183e+19_qp, &
        1.2506560792777349174800412499048537e+20_qp, -2.0274872685104884192877639085110495e+20_qp, &
        3.2868385578440478117744294146024242e+20_qp, -5.3284219699525345302225102269276945e+20_qp ]
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
contains

    function L_8_3(s) result(z)
        complex(qp), intent(in) :: s
        complex(qp) :: z, pair(2)
        pair=evaluate_L(s,.false.)
        z=pair(1)
    end function L_8_3

    function L_8_3_prime(s) result(pair)
        ! pair(1) = L(s,chi_{8,3}), pair(2) = L'(s,chi_{8,3}).
        complex(qp), intent(in) :: s
        complex(qp) :: pair(2)
        pair=evaluate_L(s,.true.)
    end function L_8_3_prime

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

        if (s%im==0 .and. s%re<0 .and. mod(s%re,2.0_qp)==-one) then
            ! L(-2k-1)=0. Only the derivative of the cosine contributes.
            f=0
            if (.not.want_prime) return
            right=regular_L(1-s,.false.)
            f(2)=sqrt2*exp(real(ln_gamma_half_plane(1-s),qp)+s%re*lnpi4)*right(1)%re
            if (mod(s%re,4.0_qp)==-3) f(2)=-f(2)
            return
        end if
        f=regular_L(s,want_prime)
    end function evaluate_L

    function reflection_factor(s,want_prime) result(X)
        ! X(s)=(sqrt(8)/pi)*(pi/4)**s*Gamma(1-s)*cos(pi*s/2), Re(s)<1/2.
        complex(qp), intent(in) :: s
        logical, intent(in) :: want_prime
        complex(qp) :: X(2), log_factor, u, factor
        real(qp) :: d, k

        X(2)=0
        if (abs(s%im)<200) log_factor=lnpi4*s+ln_gamma_half_plane(1-s)
        if (abs(s%im)<26) then
            ! Reduce the argument about an odd integer and avoid dividing by a small cosine.
            k=anint((s%re+1)/2)
            u=(pi/2)*cmplx(s%re-(2*k-1),s%im,qp)
            factor=(2*sqrt2/pi)*exp(log_factor)
            if (mod(k,2.0_qp)/=0) factor=-factor
            X(1)=factor*sin(u)
            if (want_prime) X(2)=X(1)*(lnpi4-psi_half_plane(1-s))+factor*(pi/2)*cos(u)
            return
        end if

        ! The omitted exponential has modulus at most exp(-26*pi).
        d=sign(one,s%im)
        if (abs(s%im)<200) then
            X(1)=(sqrt2/pi)*exp(log_factor-d*(pi/2)*ii*s)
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
        ! Specialization to chi_{8,3} of the quadrature in A. Kuznetsov,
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
        complex(qp), parameter :: phase(0:7)=[one_c,-(one_c+ii)/sqrt2,(one_c-ii)/sqrt2,-ii, &
            ii,(-one_c+ii)/sqrt2,(one_c+ii)/sqrt2,-one_c]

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

end module L_chi_8_3_module
