# Expected values: tools/combtest/test_expected.py, which applies the
# independent implementation of tools/combtest/combtest_reference.py (one
# trial at a time, the intersections enumerated with itertools, the Dunnett
# probabilities by adaptive quadrature). tools/combtest/mutation_check.py
# checks that eleven errors of an implementation change these values.

# Analysis output of one hypothesis from statistics on the benefit-positive
# scale and events (one row per trial, one column per look)
ct_data <- function(z, d = NULL, look_value = NULL, cutoff = NULL) {
  nsim <- nrow(z)
  k <- ncol(z)
  x <- data.frame(sim = rep(seq_len(nsim), each = k), look = rep(seq_len(k), nsim),
                  logrank.z = -as.vector(t(z)))
  if (!is.null(d)) {
    x$n.event <- as.vector(t(d))
  }
  if (!is.null(look_value)) {
    x$look.value <- rep(look_value, nsim)
  }
  if (!is.null(cutoff)) {
    x$cutoff <- as.vector(t(cutoff))
  }
  x
}

# Case 1 of test_expected.py: three hypotheses, three looks, six trials,
# hypotheses dropped after looks 1 and 2
case1_data <- function() {
  z1 <- c(3.3755839641, 4.3021563651, 4.5242780133, 2.0918109819, 2.7656443596, 2.7945040239,
    -0.2065176672, 1.113293248, 1.2277015983, 1.5729692885, 3.0271952063, 2.7470647653,
    0.353906996, 1.2021109654, 0.3258834078, 2.6932881494, 3.2199224327, 2.9975364276)
  z2 <- c(1.0667283376, 2.5183521876, 2.3689438427, 1.6924793123, 2.0957886311, 1.9397087213,
    1.817061891, 0.9201308858, 1.6872472986, 1.1547552988, 0.3617631089, 0.5005124232,
    -1.1316154458, -1.7730814603, -2.002035837, 0.92182725, 2.3006519187, 2.2637882402)
  z3 <- c(1.0650143187, 1.2518632267, 1.3224112235, 2.0314508503, 4.1888689493, 4.6421006989,
    0.6626660139, 1.5735893376, 2.0747793893, 3.1471337192, 3.6273440569, 3.3108875546,
    -0.4286950867, -0.1804063016, -0.7847461448, -0.1482889763, 0.8084709908, 0.6255285424)
  d1 <- c(86, 163, 277, 121, 197, 320, 95, 173, 286, 121, 196, 303, 108, 200, 326, 89, 188,
    315)
  d2 <- c(108, 196, 310, 107, 203, 302, 104, 193, 342, 119, 201, 337, 86, 172, 315, 114, 207,
    342)
  d3 <- c(117, 203, 304, 90, 157, 298, 87, 157, 273, 98, 173, 300, 86, 169, 312, 123, 190, 293)
  lv <- c(100, 180, 300)
  list(H1 = ct_data(matrix(z1, 6, 3, byrow = TRUE), matrix(d1, 6, 3, byrow = TRUE), lv),
       H2 = ct_data(matrix(z2, 6, 3, byrow = TRUE), matrix(d2, 6, 3, byrow = TRUE), lv),
       H3 = ct_data(matrix(z3, 6, 3, byrow = TRUE), matrix(d3, 6, 3, byrow = TRUE), lv))
}
case1_selected <- function() {
  s2 <- c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, TRUE, FALSE,
    FALSE, FALSE, TRUE, TRUE, FALSE)
  s3 <- c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE,
    FALSE, FALSE, TRUE, FALSE, FALSE)
  list(matrix(s2, 6, 3, byrow = TRUE), matrix(s3, 6, 3, byrow = TRUE))
}

test_that("combtest_fast gives the Bonferroni closed test of the reference", {
  dat <- case1_data()
  r <- combtest_fast(dat, bounds = c(2.9, 2.5, 2.05), selected = case1_selected(),
                     details = TRUE)
  expect_s3_class(r, "combtest_fast")
  expect_identical(r$decisions$look, c(1L, NA, NA, 2L, NA, 2L, NA, NA, NA, 2L, NA, 2L, NA, NA,
    NA, 2L, NA, NA))
  zr <- c(3.375583964100001, 4.310691587950224, 4.545824165746668, 1.0667283375999996,
    2.5128622248786274, 2.328675509795444, 3.17991467263983, 4.004874293495719,
    4.1051754062135295, 1.0650143186999999, 1.2478924480303617, 1.2951621326652165,
    3.17991467263983, 4.004874293495719, 4.1051754062135295, 0.5648305082093117,
    1.9724955219633882, 1.4554155206979844, 3.0604866169374842, 3.8161611698242273,
    3.8255906023495494, 2.0918109819, 2.7679925212274856, 2.7811754438806844,
    1.6924793122999997, NA, NA, 1.7933883118890646, 2.545561395837005, 2.6088810350175837,
    2.0314508503, 4.21933924914397, 4.740921530548721, 1.7933883118890646, 3.9319291949870063,
    4.346021431980889, 1.725604656289366, 3.991374955654848, 4.564341148106059,
    1.6010480244154883, 3.7885672091194174, 4.23497371523201, -0.20651766719999998, NA, NA,
    1.8170618909999998, 0.9481949573648024, 1.6888499293709949, 1.48171826773286,
    0.6982445782160008, 1.4952391982066873, 0.6626660139000002, NA, NA, -0.01891233661284594,
    NA, NA, 1.48171826773286, 0.6982445782160008, 1.4952391982066873, 1.2601287748922316,
    0.5330815218522184, 1.367304444865558, 1.5729692885000002, 3.1029328689202944, NA,
    1.1547552987999994, 0.3109008565068777, NA, 1.1966272884489002, 2.6725173364105133, NA,
    3.1471337192000006, 3.6201570050785272, 3.3449464999558858, 2.938542842617534,
    3.9708645331389407, 3.6166033830693958, 2.938542842617534, 3.2502257633741727,
    3.0583989922833266, 2.81050473058765, 3.7827106466488347, 3.4708600092893196,
    0.35390699600000003, NA, NA, -1.1316154458, NA, NA, -0.5929974897166702, NA, NA,
    -0.4286950867, NA, NA, -0.5929974897166702, NA, NA, -21.273453560965322, NA, NA,
    -21.273453560965322, NA, NA, 2.6932881494000003, 3.263147514885858, 3.0356135894145546,
    0.9218272499999998, 2.2949311339960348, NA, 2.4534271822159623, 3.2603622585133336,
    3.0334561391054136, -0.1482889763, NA, NA, 2.4534271822159623, 3.0843657056284064,
    2.897129795442767, 0.36751167846133903, 1.8817687010136703, NA, 2.303952185259263,
    3.1489501738027488, 2.947156709375345)
  expect_identical(is.na(r$intersections$z), is.na(zr))
  expect_lt(max(abs(r$intersections$z - zr), na.rm = TRUE), 1e-12)
  pr <- c(0.0003682960602987297, 0.0035510366692144473, 0.028190329504907893,
    0.1430472634822793, 0.004988076229011545, 0.2728074299546911, 0.0007365921205974594,
    0.007102073338428895, 0.05638065900981579, 0.14343472508932842, 0.247898899693,
    0.30171258773045617, 0.0007365921205974594, 0.007102073338428895, 0.05638065900981579,
    0.2860945269645586, 0.00997615245802309, 0.5456148599093822, 0.0011048881808961891,
    0.010653110007643341, 0.08457098851472368, 0.018227713795934925, 0.034894862284475886,
    0.1568857445831044, 0.04527731066033957, NA, NA, 0.03645542759186985, 0.034894862284475886,
    0.1568857445831044, 0.021104640276582837, 2.477093732075354e-05, 0.009944348919019306,
    0.03645542759186985, 4.954187464150708e-05, 0.01988869783803861, 0.042209280553165675,
    2.477093732075354e-05, 0.009944348919019306, 0.05468314138780478, 4.954187464150708e-05,
    0.01988869783803861, 0.5818067171252282, NA, NA, 0.034603818576181056, 0.7288188117633179,
    0.06564820431275767, 0.06920763715236211, 0.7288188117633179, 0.06564820431275767,
    0.25377224047307045, NA, NA, 0.5075444809461409, NA, NA, 0.06920763715236211,
    0.7288188117633179, 0.06564820431275767, 0.10381145572854317, 0.7288188117633179,
    0.06564820431275767, 0.05786296482897688, 0.0018911705527653766, NA, 0.12409532361230918,
    0.7952302800573483, NA, 0.11572592965795377, 0.0037823411055307532, NA,
    0.000824397696445368, 0.027961639038204256, 0.19626005392163248, 0.001648795392890736,
    0.0037823411055307532, 0.19626005392163248, 0.001648795392890736, 0.05592327807640851,
    0.19626005392163248, 0.002473193089336104, 0.00567351165829613, 0.19626005392163248,
    0.36170429194175424, NA, NA, 0.8711019282431746, NA, NA, 0.7234085838835085, NA, NA,
    0.6659274316436908, NA, NA, 0.7234085838835085, NA, NA, 1.0, NA, NA, 1.0, NA, NA,
    0.0035375546343032094, 0.02981404676490671, 0.21092860885214082, 0.17830934556214045,
    0.007937809497721635, NA, 0.007075109268606419, 0.01587561899544327, 0.21092860885214082,
    0.5589426425920002, NA, NA, 0.007075109268606419, 0.02981404676490671, 0.21092860885214082,
    0.3566186911242809, 0.007937809497721635, NA, 0.010612663902909629, 0.01587561899544327,
    0.21092860885214082)
  expect_lt(max(abs(r$intersections$p - pr), na.rm = TRUE), 1e-14)
  expect_identical(nrow(r$intersections), 6L * 7L * 3L)
  expect_identical(r$decisions$rejected, !is.na(r$decisions$look))
  expect_equal(r$weights, sqrt(c(100, 80, 120)))
  expect_equal(r$info.frac, c(100, 180, 300) / 300)
  # the numbers tested at each look are the numbers of selected hypotheses
  i1 <- r$intersections[r$intersections$intersection == "H1,H2,H3", ]
  expect_identical(i1$n.tested, c(3L, 3L, 3L, 3L, 2L, 2L, 3L, 1L, 1L, 3L, 3L, 1L,
                                  3L, 0L, 0L, 3L, 2L, 1L))
  expect_identical(r$trials$n.selected, c(3L, 2L, 1L, 1L, 0L, 1L))
  expect_identical(r$trials$n.rejected, as.integer(rowSums(matrix(r$decisions$rejected, 6, 3,
                                                                    byrow = TRUE))))
})

test_that("combtest_fast gives the Simes, Sidak and Dunnett closed tests of the reference", {
  dat <- case1_data()
  sel <- case1_selected()
  up <- c(2.9, 2.5, 2.05)
  rs <- combtest_fast(dat, bounds = up, selected = sel, intersection = "simes", details = TRUE)
  expect_identical(rs$decisions$look, c(1L, 3L, NA, 2L, NA, 2L, NA, NA, NA, 2L, NA, 2L, NA, NA,
    NA, 2L, NA, NA))
  zr <- c(3.375583964100001, 4.310691587950224, 4.545824165746668, 1.0667283375999996,
    2.5128622248786274, 2.328675509795444, 3.17991467263983, 4.08793832296953,
    4.16951652677772, 1.0650143186999999, 1.2478924480303617, 1.2951621326652165,
    3.17991467263983, 4.004874293495719, 4.1051754062135295, 1.0650143186999999,
    2.3453105224640716, 2.1452185178869705, 3.0604866169374842, 3.9033144535911464,
    3.8930992456688625, 2.0918109819, 2.7679925212274856, 2.7811754438806844,
    1.6924793122999997, NA, NA, 1.7933883118890646, 2.545561395837005, 2.6088810350175837,
    2.0314508503, 4.21933924914397, 4.740921530548721, 2.0314508503, 4.109370534581343,
    4.483466902616408, 1.725604656289366, 3.991374955654848, 4.564341148106059,
    1.8569805534427792, 3.979328053305571, 4.382736429760298, -0.20651766719999998, NA, NA,
    1.8170618909999998, 0.9481949573648024, 1.6888499293709949, 1.48171826773286,
    0.6982445782160008, 1.4952391982066873, 0.6626660139000002, NA, NA, -0.01891233661284594,
    NA, NA, 1.48171826773286, 0.6982445782160008, 1.4952391982066873, 1.2601287748922316,
    0.5330815218522184, 1.367304444865558, 1.5729692885000002, 3.1029328689202944, NA,
    1.1547552987999994, 0.3109008565068777, NA, 1.1966272884489002, 2.6725173364105133, NA,
    3.1471337192000006, 3.6201570050785272, 3.3449464999558858, 2.938542842617534,
    3.9708645331389407, 3.6166033830693958, 2.938542842617534, 3.2502257633741727,
    3.0583989922833266, 2.81050473058765, 3.7827106466488347, 3.4708600092893196,
    0.35390699600000003, NA, NA, -1.1316154458, NA, NA, -0.5929974897166702, NA, NA,
    -0.4286950867, NA, NA, -0.4286950867, NA, NA, -1.1316154458, NA, NA, -1.1316154458, NA, NA,
    2.6932881494000003, 3.263147514885858, 3.0356135894145546, 0.9218272499999998,
    2.2949311339960348, NA, 2.4534271822159623, 3.2603622585133336, 3.0334561391054136,
    -0.1482889763, NA, NA, 2.4534271822159623, 3.0843657056284064, 2.897129795442767,
    0.36751167846133903, 1.8817687010136703, NA, 2.303952185259263, 3.1489501738027488,
    2.947156709375345)
  expect_identical(is.na(rs$intersections$z), is.na(zr))
  expect_lt(max(abs(rs$intersections$z - zr), na.rm = TRUE), 1e-12)
  rk <- combtest_fast(dat, bounds = up, selected = sel, intersection = "sidak", details = TRUE)
  expect_identical(rk$decisions$look, c(1L, NA, NA, 2L, NA, 2L, NA, NA, NA, 2L, NA, 2L, NA, NA,
    NA, 2L, NA, NA))
  zr <- c(3.375583964100001, 4.310691587950224, 4.545824165746668, 1.0667283375999996,
    2.5128622248786274, 2.328675509795444, 3.1799680408761315, 4.005340324596521,
    4.109991847252594, 1.0650143186999999, 1.2478924480303617, 1.2951621326652165,
    3.1799680408761315, 4.005340324596521, 4.109991847252594, 0.6260776443359349,
    2.0187707818853076, 1.6094447433525627, 3.060596910954727, 3.8171391734870435,
    3.836086189119805, 2.0918109819, 2.7679925212274856, 2.7811754438806844,
    1.6924793122999997, NA, NA, 1.7975625589746422, 2.5486726959164163, 2.6112910376961063,
    2.0314508503, 4.21933924914397, 4.740921530548721, 1.7975625589746422, 3.9350424974794547,
    4.349733601789466, 1.7305741280719684, 3.99507898122757, 4.567210273977475,
    1.6100593613192857, 3.7952858654941357, 4.241478580149231, -0.20651766719999998, NA, NA,
    1.8170618909999998, 0.9481949573648024, 1.6888499293709949, 1.4907755776605345,
    0.7049954984465222, 1.500468438531564, 0.6626660139000002, NA, NA, 0.1430024302961827, NA,
    NA, 1.4907755776605345, 0.7049954984465222, 1.500468438531564, 1.2800679570575344,
    0.5479433107646744, 1.3788163370561164, 1.5729692885000002, 3.1029328689202944, NA,
    1.1547552987999994, 0.3109008565068777, NA, 1.2139793391033882, 2.685662488966861, NA,
    3.1471337192000006, 3.6201570050785272, 3.3449464999558858, 2.9386706390808923,
    3.971171484617588, 3.616841146662375, 2.9386706390808923, 3.2549711716283847,
    3.0620747697112303, 2.8107700442554364, 3.783350598138356, 3.471355713581579,
    0.35390699600000003, NA, NA, -1.1316154458, NA, NA, -0.23418311631297656, NA, NA,
    -0.4286950867, NA, NA, -0.23418311631297656, NA, NA, -1.2180395020772579, NA, NA,
    -0.6431748108724732, NA, NA, 2.6932881494000003, 3.263147514885858, 3.0356135894145546,
    0.9218272499999998, 2.2949311339960348, NA, 2.4540638470717626, 3.261895071459833,
    3.0346434509083426, -0.1482889763, NA, NA, 2.4540638470717626, 3.084840247593891,
    2.8974973740686463, 0.454249947655209, 1.9464195897363932, NA, 2.3052901185217314,
    3.1510056813585097, 2.9487488986816377)
  expect_identical(is.na(rk$intersections$z), is.na(zr))
  expect_lt(max(abs(rk$intersections$z - zr), na.rm = TRUE), 1e-12)
  rd <- combtest_fast(dat, bounds = up, selected = sel, intersection = "dunnett",
                      alloc = c(1, 2, 0.5), details = TRUE)
  expect_identical(rd$decisions$look, c(1L, NA, NA, 2L, NA, 2L, NA, NA, NA, 2L, NA, 2L, NA, NA,
    NA, 2L, NA, NA))
  zr <- c(3.375583964100001, 4.310691587950224, 4.545824165746668, 1.0667283375999996,
    2.5128622248786274, 2.328675509795444, 3.189000672268674, 4.026990012034442,
    4.162408385772511, 1.0650143186999999, 1.2478924480303617, 1.2951621326652165,
    3.1827895708767087, 4.013748753031895, 4.135729973569498, 0.7237804935781473,
    2.102085942217835, 1.767028434432314, 3.07146242178604, 3.845136685361081,
    3.9100140190259354, 2.0918109819, 2.7679925212274856, 2.7811754438806844,
    1.6924793122999997, NA, NA, 1.8435217100850534, 2.5829286246067706, 2.6378255659614287,
    2.0314508503, 4.21933924914397, 4.740921530548721, 1.821193751973968, 3.9531322307122867,
    4.374340054527078, 1.763803027248397, 4.019846340352897, 4.586394987861861,
    1.6761286060655998, 3.8450070549066075, 4.290586653486849, -0.20651766719999998, NA, NA,
    1.8170618909999998, 0.9481949573648024, 1.6888499293709949, 1.5529441576041094,
    0.7513332220526767, 1.5363614848971239, 0.6626660139000002, NA, NA, 0.26174671142712674,
    NA, NA, 1.5341695656992242, 0.73733946746963, 1.525521969206913, 1.371991096404297,
    0.61645877352619, 1.4318881863027253, 1.5729692885000002, 3.1029328689202944, NA,
    1.1547552987999994, 0.3109008565068777, NA, 1.2940173986056127, 2.7568069008266796, NA,
    3.1471337192000006, 3.6201570050785272, 3.3449464999558858, 2.9429791019037608,
    3.978859742064914, 3.6227964452733445, 2.9451890454338625, 3.285595236945011,
    3.0857960687041226, 2.8261728312966334, 3.8097150052120985, 3.4917774954874266,
    0.35390699600000003, NA, NA, -1.1316154458, NA, NA, -0.00945768744720525, NA, NA,
    -0.4286950867, NA, NA, -0.08105927011891029, NA, NA, -0.9197232036786811, NA, NA,
    -0.2790340670014714, NA, NA, 2.6932881494000003, 3.263147514885858, 3.0356135894145546,
    0.9218272499999998, 2.2949311339960348, NA, 2.476403789432154, 3.29962518931903,
    3.0638690745321653, -0.1482889763, NA, NA, 2.4635022394225956, 3.0918752098921503,
    2.9029466324331175, 0.5661129497341127, 2.0297973486749368, NA, 2.3350853739289303,
    3.1942926614731078, 2.9822788492999277)
  expect_identical(is.na(rd$intersections$z), is.na(zr))
  expect_lt(max(abs(rd$intersections$z - zr), na.rm = TRUE), 1e-11)
  pr <- c(0.0003682960602987297, 0.0035510366692144473, 0.028190329504907893,
    0.1430472634822793, 0.004988076229011545, 0.2728074299546911, 0.0007138277281459342,
    0.006660430906947566, 0.04954205452278031, 0.14343472508932842, 0.247898899693,
    0.30171258773045617, 0.0007293179012341998, 0.006905225112921951, 0.05225783196274138,
    0.2346002533427352, 0.00954119025472969, 0.4131698991955863, 0.001065064874674508,
    0.009805570144680744, 0.07038043139685425, 0.018227713795934925, 0.034894862284475886,
    0.1568857445831044, 0.04527731066033957, NA, NA, 0.03262643746234624, 0.034894862284475886,
    0.1568857445831044, 0.021104640276582837, 2.477093732075354e-05, 0.009944348919019306,
    0.034288704954516545, 4.9395578735256276e-05, 0.018999733173910772, 0.03888257383262695,
    2.477093732075354e-05, 0.009944348919019306, 0.04685650231605953, 4.9395578735256276e-05,
    0.018999733173910772, 0.5818067171252282, NA, NA, 0.034603818576181056, 0.7288188117633179,
    0.06564820431275767, 0.06021823806427108, 0.7288188117633179, 0.06564820431275767,
    0.25377224047307045, NA, NA, 0.3967583625429483, NA, NA, 0.06249397138806086,
    0.7288188117633179, 0.06564820431275767, 0.08503310478027798, 0.7288188117633179,
    0.06564820431275767, 0.05786296482897688, 0.0018911705527653766, NA, 0.12409532361230918,
    0.7952302800573483, NA, 0.09782970557008881, 0.0035891763988008295, NA,
    0.000824397696445368, 0.027961639038204256, 0.19626005392163248, 0.0016253518057606049,
    0.003703835952909941, 0.19626005392163248, 0.0016137869623819535, 0.050964660121224074,
    0.19626005392163248, 0.0023553919593484554, 0.005312209026338316, 0.19626005392163248,
    0.36170429194175424, NA, NA, 0.8711019282431746, NA, NA, 0.5037730151494115, NA, NA,
    0.6659274316436908, NA, NA, 0.5323025916052528, NA, NA, 0.8211412880901418, NA, NA,
    0.609890659524797, NA, NA, 0.0035375546343032094, 0.02981404676490671, 0.21092860885214082,
    0.17830934556214045, 0.007937809497721635, NA, 0.006635669423511309, 0.014601541786629419,
    0.21092860885214082, 0.5589426425920002, NA, NA, 0.006879351798063234, 0.02981404676490671,
    0.21092860885214082, 0.28565850035902407, 0.007937809497721635, NA, 0.00976948061729966,
    0.014601541786629419, 0.21092860885214082)
  expect_lt(max(abs(rd$intersections$p - pr), na.rm = TRUE), 1e-12)
  expect_identical(rd$alloc, c(1, 2, 0.5))
  # Simes, Sidak and Dunnett are not more conservative than Bonferroni
  rb <- combtest_fast(dat, bounds = up, selected = sel, details = TRUE)
  pb <- rb$intersections$p
  expect_true(all(rs$intersections$p <= pb + 1e-15, na.rm = TRUE))
  expect_true(all(rk$intersections$p <= pb + 1e-15, na.rm = TRUE))
  expect_true(all(rd$intersections$p <= pb + 1e-12, na.rm = TRUE))
})

test_that("combtest_fast gives the p-value 1 to statistics that cannot be computed, with a warning", {
  z <- list(H1 = c(2.1, 2.6, 3.0, 1.2, 1.9, NA, 0.8, 1.7, 1.7),
            H2 = c(0.5, 1.1, 1.6, 2.4, 2.2, NA, 1.3, 2.0, 2.6))
  d <- list(H1 = c(40, 90, 150, 38, 85, NA, 45, 95, 95),
            H2 = c(42, 88, 151, 41, 92, NA, 39, 80, 140))
  dat <- lapply(c(H1 = "H1", H2 = "H2"), function(h) {
    ct_data(matrix(z[[h]], 3, 3, byrow = TRUE), matrix(d[[h]], 3, 3, byrow = TRUE))
  })
  expect_warning(r <- combtest_fast(dat, weights = c(1, 1, 2)),
                 "^3 stage-wise statistics of selected hypotheses could not be computed")
  e1 <- c(2.1, 1.6099689437998483, 1.559079824634438, 1.2, 1.4761300350081406, NA, 0.8,
    1.5843416494149263, NA)
  e2 <- c(0.5, 1.0436744216249199, 1.177008392440403, 2.4, 0.8029430792611243, NA, 1.3,
    1.525824903562612, 1.6621645255365582)
  expect_equal(r$H1$stage.z, e1, tolerance = 1e-13)
  expect_equal(r$H2$stage.z, e2, tolerance = 1e-13)
  e1 <- c(2.1, 2.623344198152366, 2.787571825187729, 1.2, 1.8923096950912488, NA, 0.8,
    1.685984148966812, NA)
  e2 <- c(0.5, 1.0915426514752025, 1.5912257718119942, 2.4, 2.264822771100062, NA, 1.3,
    1.9981599517549447, 2.510789838069603)
  expect_equal(r$H1$comb.z, e1, tolerance = 1e-13)
  expect_equal(r$H2$comb.z, e2, tolerance = 1e-13)
  expect_identical(which(is.na(r$H1$stage.z)), c(6L, 9L))
  expect_identical(which(is.na(r$H1$comb.z)), c(6L, 9L))
  expect_identical(which(is.na(r$H2$stage.z)), 6L)
  expect_identical(which(is.na(r$H2$comb.z)), 6L)
  expect_equal(attr(r, "info.frac"), c(1, 2, 6) / 6)
  expect_identical(names(r$H1), c(names(dat$H1), "stage.z", "comb.z"))
  sel3 <- matrix(c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE), 3, 2, byrow = TRUE)
  expect_warning(rb <- combtest_fast(dat, bounds = c(3.0, 2.6, 2.0), weights = c(1, 1, 2),
                                     selected = list(c(TRUE, TRUE), sel3), details = TRUE),
                 "^2 stage-wise statistics")
  expect_identical(rb$decisions$look, c(3L, NA, NA, NA, NA, NA))
  zr <- c(2.1, 2.623344198152366, 2.787571825187729, 0.5000000000000001, 1.0915426514752027,
    1.5912257718119942, 1.8025578463966183, 2.1517309561630396, 2.205861289250569,
    1.2000000000000004, 1.8923096950912492, -16.27717658520187, 2.4000000000000004,
    2.264822771100063, NA, 2.1346434713482685, 2.273611209067104, -16.0570320534655, 0.8,
    1.685984148966812, -16.396298694797512, 1.3000000000000003, 1.9981599517549447,
    2.510789838069603, 0.8647027889123304, 1.4671228569742398, 1.9100191605508854)
  expect_identical(is.na(rb$intersections$z), is.na(zr))
  expect_lt(max(abs(rb$intersections$z - zr), na.rm = TRUE), 1e-12)
})

test_that("a look without new events adds no evidence at that look or later", {
  # Expected values from the formulas, with the stage-wise statistic
  # -qnorm(1e-100, lower.tail = FALSE) (p-value 1) at look 2; with the
  # statistic 0 instead, the closed test would reject at look 3
  # (combined statistic 2.53), and the Fisher test at look 2 (product 0.003)
  qmax <- qnorm(1e-100, lower.tail = FALSE)
  x <- data.frame(sim = 1L, look = 1:3, logrank.z = -c(2.9, 2.9, 3.1), n.event = c(50, 50, 100))
  s3 <- (sqrt(100) * 3.1 - sqrt(50) * 2.9) / sqrt(50)
  expect_warning(r <- combtest_fast(x, weights = c(1, 1, 1)),
                 "^1 stage-wise statistic of selected hypotheses could not be computed")
  expect_equal(r$H1$stage.z, c(2.9, NA, s3), tolerance = 1e-14)
  expect_equal(r$H1$comb.z, c(2.9, NA, (2.9 - qmax + s3) / sqrt(3)), tolerance = 1e-14)
  expect_warning(rb <- combtest_fast(x, bounds = c(2.96, 2.4, 2.0), weights = c(1, 1, 1),
                                     details = TRUE), "was given the p-value 1.", fixed = TRUE)
  expect_equal(rb$intersections$p, pnorm(c(2.9, -qmax, s3), lower.tail = FALSE),
               tolerance = 1e-14)
  expect_equal(rb$intersections$z, c(2.9, (2.9 - qmax) / sqrt(2), (2.9 - qmax + s3) / sqrt(3)),
               tolerance = 1e-13)
  expect_false(any(rb$intersections$rejected))
  expect_identical(rb$decisions$look, NA_integer_)
  p1 <- 0.006
  x2 <- data.frame(sim = 1L, look = 1:2, logrank.z = rep(qnorm(p1), 2), n.event = c(50, 50))
  expect_warning(rf <- combtest_fast(x2, bounds = data.frame(alpha.spent = c(0.005, 0.025),
                                                             info.frac = c(0.5, 1)),
                                     combination = "fisher", details = TRUE), "^1 stage-wise")
  expect_equal(rf$intersections$p, c(p1, 1), tolerance = 1e-12)
  expect_equal(rf$intersections$product, c(p1, p1), tolerance = 1e-12)
  expect_false(any(rf$intersections$rejected))
  # without bounds, graphtest_fast() does not test the look of a dropped group
  dat <- list(H1 = data.frame(sim = 1L, look = 1:2, logrank.z = c(-3.5, -3.6),
                              n.event = c(50, 100)),
              H2 = data.frame(sim = 1L, look = 1:2, logrank.z = c(-2.9, NA), n.event = c(50, NA)))
  expect_warning(cmb <- combtest_fast(dat, weights = sqrt(c(0.5, 0.5))), "^1 stage-wise")
  expect_equal(cmb$H2$comb.z, c(2.9, NA), tolerance = 1e-14)
  expect_identical(is.na(cmb$H2$comb.z), c(FALSE, TRUE))
  g <- graph_fast(weights = c(H1 = 0.5, H2 = 0.5), transition = matrix(c(0, 1, 1, 0), 2))
  expect_identical(graphtest_fast(cmb, g)$decisions$rejected, c(TRUE, FALSE))
})

test_that("combtest_fast takes the statistics of the looks as stage-wise statistics on request", {
  z1 <- matrix(c(2.5, 0.3, 1.9, 1.8, -0.5, 2.0, 2.3, 2.6), 4, 2, byrow = TRUE)
  z2 <- matrix(c(1.0, 2.9, 2.0, 1.7, 0.2, -1.0, 2.2, 2.4), 4, 2, byrow = TRUE)
  r <- combtest_fast(list(H1 = ct_data(z1), H2 = ct_data(z2)), bounds = c(2.7, 2.0),
                     weights = sqrt(c(0.4, 0.6)), intersection = "simes",
                     increments = FALSE, details = TRUE)
  expect_identical(r$decisions$look, c(NA, 2L, 2L, 2L, NA, NA, 2L, 2L))
  zr <- c(2.5, 1.8135178308566346, 1.0, 2.878785872833978, 2.243902717034044,
    3.4915510716685665, 1.9000000000000001, 2.595939515498655, 2.000000000000001,
    2.5817254017778737, 1.9000000000000001, 2.518479848574506, -0.5000000000000001,
    1.2329655724661295, 0.20000000000000012, -0.6481055628347482, -0.5000000000000001,
    0.9929516651761816, 2.3000000000000003, 3.4685990637053115, 2.2000000000000006,
    3.2504341766536475, 2.2000000000000006, 3.2504341766536475)
  expect_lt(max(abs(r$intersections$z - zr)), 1e-12)
  # case 5: an intersection rejected at look 1 and not at look 2, and the
  # truncation of a very large statistic
  y1 <- matrix(c(3.2, -3.0, 22.0, 1.0), 2, 2, byrow = TRUE)
  y2 <- matrix(c(2.8, 2.4, 0.5, 1.0), 2, 2, byrow = TRUE)
  r5 <- combtest_fast(list(H1 = ct_data(y1), H2 = ct_data(y2)), bounds = c(2.9, 3.65),
                      weights = c(1, 1), increments = FALSE, details = TRUE)
  expect_identical(r5$decisions$look, c(1L, 2L, 1L, NA))
  zr <- c(3.2, 0.14142135623731086, 2.8000000000000003, 3.6769552621700474, 2.9945442605773467,
    3.62688342722345, 21.273453560965322, 15.749710053402232, 0.5000000000000001,
    1.0606601717798212, 21.273453560965322, 15.378643642560903)
  expect_lt(max(abs(r5$intersections$z - zr)), 1e-12)
  i12 <- r5$intersections[r5$intersections$intersection == "H1,H2" & r5$intersections$sim == 1, ]
  expect_lt(i12$z[2L], 3.65)
  expect_identical(i12$rejected, c(TRUE, TRUE))
  # case 6: Dunnett with stage-wise statistics far below zero, whose
  # intersection statistics are the truncation and not NaN
  y1 <- matrix(c(1.0, -40.0, 2.0, -9.0), 2, 2, byrow = TRUE)
  y2 <- matrix(c(0.5, -40.0, -30.0, -9.0), 2, 2, byrow = TRUE)
  r6 <- combtest_fast(list(H1 = ct_data(y1), H2 = ct_data(y2)), bounds = c(2.9, 2.0),
                      weights = c(1, 1), intersection = "dunnett", increments = FALSE,
                      details = TRUE)
  # no rejection: every look is NA (integer)
  expect_identical(r6$decisions$look, as.integer(c(NA, NA, NA, NA)))
  expect_false(any(r6$decisions$rejected))
  zr <- c(1.0, -14.335496491029138, 0.5000000000000001, -14.689049881622411,
    0.6594718352556813, -14.576286265504857, 2.000000000000001, -13.62838970984259,
    -21.273453560965322, -30.08520654443137, 1.7341321665108471, -13.816386657802147)
  expect_true(all(is.finite(r6$intersections$z)))
  expect_lt(max(abs(r6$intersections$z - zr)), 1e-12)
})

test_that("the Dunnett probabilities equal those of the reference", {
  lam <- c(0.7071067811865476, 0.816496580927726, 0.5773502691896257, 0.8660254037844386)
  cc <- c(-1.0, 0.0, 0.7, 1.5, 1.96, 2.4, 3.1, 4.0, 5.5, -9.0, -40.0)
  sel <- matrix(c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, TRUE,
    FALSE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE,
    TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE,
    FALSE, TRUE, TRUE, FALSE), 11, 4, byrow = TRUE)
  p <- .dunnett_p(cc, lam, sel, .gauss_hermite(128L))
  pr <- c(0.9747232507306673, 0.6830698817996926, 0.33850457892060626, 0.06680720126885807,
    0.0441688224664045, 0.02098843500019887, 0.0034683643375572094, 6.209894148849315e-05,
    5.688547980991857e-08, 1.0000000000000002, 1.0000000000000002)
  expect_lt(max(abs(p - pr)), 1e-12)
  # thresholds far below zero: the probability is 1, not above it
  expect_true(all(p <= 1))
  expect_identical(p[cc < -8], c(1, 1))
  gh <- .gauss_hermite(128L)
  expect_equal(sum(gh$w), 1, tolerance = 1e-14)
  expect_equal(sum(gh$w * gh$x^2), 1, tolerance = 1e-12)
})

test_that("Dunnett probabilities with a shared allocation ratio equal those of the reference", {
  # hypotheses 1, 3 and 4 have the same allocation ratio, and hypothesis 1 is
  # selected in every trial
  lam <- c(0.7071067811865476, 0.816496580927726, 0.7071067811865476, 0.7071067811865476)
  cc <- c(0.5, 1.2, 2.0, -0.3, 2.6, 3.3, 1.7, 4.2, -9.0, -2.5, 2.24, 5.0)
  sel <- matrix(c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, FALSE,
    TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, TRUE, FALSE,
    FALSE, FALSE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE,
    TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE), 12, 4, byrow = TRUE)
  gh <- .gauss_hermite(128L)
  p <- .dunnett_p(cc, lam, sel, gh)
  pr <- c(0.58740133951735, 0.18485735525546246, 0.04144731766119543, 0.7765114740656559,
    0.012431010551514375, 0.0013931266845290157, 0.04456546275854304, 3.9299673795224325e-05,
    1.0000000000000002, 0.999330635252474, 0.04028026232753011, 5.72478435115122e-07)
  expect_lt(max(abs(p - pr)), 1e-12)
  expect_identical(p[cc < -8], 1)
  # hypothesis 4 is selected only in a trial with one selected hypothesis
  cb <- c(1.0, 1.5, 0.2, 2.8, -1.2, 2.0)
  sb <- matrix(c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE,
    TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE),
    6, 4, byrow = TRUE)
  pb <- .dunnett_p(cb, lam, sb, gh)
  pr <- c(0.15865525393145707, 0.11190214980219274, 0.5695239026518737, 0.006960055475397591,
    0.9604546462025225, 0.022750131948179195)
  expect_lt(max(abs(pb - pr)), 1e-12)
})

test_that("combined statistics equal the cumulative statistics at the planned events", {
  z <- rbind(c(1.2, 2.0, 2.4), c(-0.3, 0.8, 1.9))
  d <- matrix(c(100, 180, 300), 2, 3, byrow = TRUE)
  x <- ct_data(z, d, look_value = c(100, 180, 300))
  r <- combtest_fast(x)
  expect_identical(names(r), "H1")
  expect_equal(r$H1$comb.z, -x$logrank.z, tolerance = 1e-12)
  expect_equal(attr(r, "weights"), sqrt(c(100, 80, 120)))
  expect_equal(attr(r, "info.frac"), c(100, 180, 300) / 300)
  inc <- (sqrt(180) * z[, 2] - sqrt(100) * z[, 1]) / sqrt(80)
  expect_equal(r$H1$stage.z[c(2L, 5L)], inc, tolerance = 1e-12)
  expect_equal(r$H1$stage.z[c(1L, 4L)], z[, 1])
  # with other numbers of events the weights stay those of the plan
  x2 <- ct_data(z, d + matrix(c(0, 30, 60), 2, 3, byrow = TRUE), look_value = c(100, 180, 300))
  r2 <- combtest_fast(x2)
  expect_equal(attr(r2, "weights"), sqrt(c(100, 80, 120)))
  expect_false(isTRUE(all.equal(r2$H1$comb.z, -x2$logrank.z)))
})

test_that("a single hypothesis gives the group sequential test of graphtest_fast", {
  z <- matrix(c(3.1, 3.3, 3.2, 1.0, 2.5, 2.4, 0.5, 1.4, 2.2, 2.2, 2.6, 2.8,
                -0.4, 0.3, 1.1, 1.9, 2.4, 2.0), 6, 3, byrow = TRUE)
  d <- matrix(c(102, 175, 290, 98, 185, 310, 100, 178, 305, 97, 181, 296,
                104, 179, 300, 99, 183, 302), 6, 3, byrow = TRUE)
  x <- ct_data(z, d, look_value = c(100, 180, 300))
  b <- gsbound_fast(c(100, 180, 300) / 300)
  r <- combtest_fast(x, bounds = b)
  cs <- combtest_fast(x)
  g <- graph_fast(c(H1 = 1))
  gt <- graphtest_fast(cs, g, col = "comb.z", direction = "upper",
                       info.frac = attr(cs, "info.frac"))
  expect_identical(r$decisions$rejected, gt$decisions$rejected)
  expect_identical(r$decisions$look, gt$decisions$look)
  expect_true(any(r$decisions$rejected) && !all(r$decisions$rejected))
  # weights that give the information fractions of the bounds are accepted
  r2 <- combtest_fast(x, bounds = b, weights = 2 * sqrt(c(100, 80, 120)))
  expect_identical(r2$decisions, r$decisions)
  expect_error(combtest_fast(x, bounds = b, weights = c(1, 1, 1)),
               "do not give the information fractions of 'bounds'")
})

test_that("combtest_fast applies the closed test to adapted simulated trials", {
  d <- simdata_fast(nsim = 60, n = c(120, 120, 120), a.time = c(0, 12), a.rate = 30,
                    e.median = list(10, 14, 16), seed = 3, adaptable = TRUE)
  cut1 <- cutoff_fast(d, event.looks = 120)
  r1 <- pairwise_fast(d, control = 1, cutoff.looks = cut1)
  z2 <- r1$logrank.z[r1$arm == 2]
  z3 <- r1$logrank.z[r1$arm == 3]
  keep <- cbind(H2 = z2 <= z3, H3 = z3 < z2)
  a <- adapt_fast(d, cutoff = cut1, arms = cbind(TRUE, keep))
  cut <- cutoff_fast(a, event.looks = c(120, 240))
  r <- pairwise_fast(a, control = 1, cutoff.looks = cut)
  dat <- list(H2 = r[r$arm == 2, ], H3 = r[r$arm == 3, ])
  b <- gsbound_fast(c(0.5, 1))
  res <- combtest_fast(dat, bounds = b, selected = keep, intersection = "dunnett",
                       details = TRUE)
  expect_identical(nrow(res$decisions), 120L)
  expect_identical(res$trials$n.selected, rep(1L, 60))
  expect_equal(res$weights, sqrt(c(0.5, 0.5)))
  expect_identical(res$summary$quantity, c("H2", "H3", "any", "all"))
  expect_equal(res$summary$probability[3L], mean(res$trials$n.rejected > 0))
  # a dropped hypothesis is rejected only if its own test rejected at look 1
  it <- res$intersections
  for (h in c("H2", "H3")) {
    dr <- res$decisions[res$decisions$hypothesis == h, ]
    dropped <- !keep[, h] & dr$rejected
    own <- it[it$intersection == h & it$look == 1L, ]
    expect_true(all(own$rejected[dropped]))
    expect_true(all(is.na(it$z[it$intersection == h & it$look == 2L][!keep[, h]])))
  }
  # the calendar time of a rejection is the cutoff of its look
  rj <- res$decisions[res$decisions$rejected, ]
  expect_equal(rj$cutoff, cut[cbind(rj$sim, rj$look)])
})

test_that("combtest_fast stops with clear errors", {
  x <- ct_data(matrix(c(1, 2, 1, 2), 2, 2, byrow = TRUE),
               matrix(c(50, 100, 50, 100), 2, 2, byrow = TRUE), look_value = c(50, 100))
  expect_error(combtest_fast(list(x, x)), "'data' must be a data frame, or a list")
  expect_error(combtest_fast(list(H1 = x, H1 = x)), "distinct names")
  expect_error(combtest_fast(x, increments = NA), "'increments' must be TRUE or FALSE")
  expect_error(combtest_fast(x, bounds = c(3, 2), details = "yes"), "'details' must be TRUE")
  expect_error(combtest_fast(x, col = c("a", "b")), "'col' must have one value")
  expect_error(combtest_fast(x, direction = "down"), "'direction' must have one value")
  expect_error(combtest_fast(x, info.col = c("a", "b")), "'info.col' must be the name")
  expect_error(combtest_fast(x[, -4]), "the columns 'sim', 'look', 'logrank.z', 'n.event'")
  expect_error(combtest_fast(x[c(1, 1, 2, 3, 4), ]), "at most one row per simulation and look")
  expect_error(combtest_fast(list(H1 = x, H2 = x[x$sim == 1, ])), "the same simulated trials")
  x3 <- x
  x3$look[x3$look == 2] <- 3
  expect_error(combtest_fast(x3), "must be numbered 1, 2")
  expect_error(combtest_fast(list(H1 = x, H2 = x[x$look == 1, ])), "the same number of looks")
  xp <- rbind(cbind(x, population = "A"), cbind(x, population = "B"))
  expect_error(combtest_fast(xp), "one population and one comparison")
  expect_error(combtest_fast(x, bounds = c(3, 2, 1)), "'bounds' must be a numeric vector")
  expect_error(combtest_fast(x, bounds = data.frame(lower = c(1, 2))), "'bounds' must be")
  expect_error(combtest_fast(x, weights = c(1, -1)), "'weights' must be positive numbers")
  xn <- x
  xn$look.value <- NULL
  expect_error(combtest_fast(xn), "'weights' must be given")
  expect_error(combtest_fast(x, selected = c(TRUE)), "'selected' is used only with 'bounds'")
  expect_error(combtest_fast(x, alloc = 2), "'alloc' is used only with 'bounds'")
  expect_error(combtest_fast(x, details = TRUE), "'details' is used only with 'bounds'")
  expect_error(combtest_fast(x, bounds = c(3, 2), alloc = 2),
               "'alloc' is used only with intersection = \"dunnett\"")
  expect_error(combtest_fast(x, bounds = c(3, 2), intersection = "dunnett", alloc = c(1, 2)),
               "'alloc' must have one positive value")
  xi <- x
  xi$logrank.z[2] <- -Inf
  expect_error(combtest_fast(list(H1 = xi, H2 = x), bounds = c(3, 2), intersection = "dunnett"),
               "The statistics of H1 must be finite or NA.", fixed = TRUE)
  many <- stats::setNames(rep(list(x), 9), paste0("H", 1:9))
  expect_error(combtest_fast(many, bounds = c(3, 2)), "at most 8 hypotheses")
  xc1 <- cbind(x, cutoff = c(10, 20, 11, 21))
  xc2 <- cbind(x, cutoff = c(10, 20, 11, 22))
  expect_error(combtest_fast(list(H1 = xc1, H2 = xc2), bounds = c(3, 2)),
               "at the same calendar times")
  expect_silent(combtest_fast(list(H1 = xc1, H2 = xc2)))
  xy <- list(H1 = x, H2 = x)
  expect_error(combtest_fast(xy, bounds = c(3, 2), selected = list(c(TRUE, FALSE), c(TRUE, TRUE))),
               "one element per look after the first \\(1\\)")
  expect_error(combtest_fast(xy, bounds = c(3, 2), selected = c(TRUE, NA)),
               "Each element of 'selected' must be a logical vector")
  expect_error(combtest_fast(xy, bounds = c(3, 2), selected = matrix(TRUE, 3, 2)),
               "Each element of 'selected'")
  expect_error(combtest_fast(xy, bounds = c(3, 2), selected = c(H1 = TRUE, H3 = FALSE)),
               "must be those of 'data'")
  x3l <- ct_data(matrix(1, 2, 3), matrix(c(50, 100, 150), 2, 3, byrow = TRUE),
                 look_value = c(50, 100, 150))
  expect_error(combtest_fast(list(H1 = x3l, H2 = x3l), bounds = c(3, 2.5, 2),
                             selected = list(c(TRUE, FALSE), c(TRUE, TRUE))),
               "cannot be selected at a later look")
  x1l <- x[x$look == 1, ]
  expect_error(combtest_fast(list(H1 = x1l, H2 = x1l), bounds = 2, weights = 1,
                             selected = c(TRUE, FALSE)), "needs at least two looks")
})

test_that("selected accepts named vectors and matrices in any order of the hypotheses", {
  dat <- case1_data()
  sel <- case1_selected()
  up <- c(2.9, 2.5, 2.05)
  r <- combtest_fast(dat, bounds = up, selected = sel)
  sel_named <- lapply(sel, function(s) {
    colnames(s) <- c("H1", "H2", "H3")
    s[, c(3, 1, 2)]
  })
  expect_identical(combtest_fast(dat, bounds = up, selected = sel_named)$decisions, r$decisions)
  v <- c(H3 = TRUE, H1 = TRUE, H2 = FALSE)
  r1 <- combtest_fast(dat, bounds = up, selected = v)
  r2 <- combtest_fast(dat, bounds = up, selected = list(c(TRUE, FALSE, TRUE),
                                                        c(TRUE, FALSE, TRUE)))
  expect_identical(r1$decisions, r2$decisions)
  expect_identical(r1$trials$n.selected, rep(2L, 6))
})

test_that("combtest_fast takes the output of pairwise_fast() as one hypothesis per arm", {
  d <- simdata_fast(nsim = 20, n = c(60, 60, 60), a.time = c(0, 8), a.rate = 22.5,
                    e.median = list(8, 11, 13), seed = 72)
  r <- pairwise_fast(d, control = 1, cutoff.looks = cutoff_fast(d, event.looks = c(50, 100)))
  by_arm <- list("2" = r[r$arm == 2, ], "3" = r[r$arm == 3, ])
  b <- gsbound_fast(c(0.5, 1))
  res <- r |> combtest_fast(bounds = b, intersection = "dunnett")
  expect_identical(res, combtest_fast(by_arm, bounds = b, intersection = "dunnett"))
  expect_identical(res$summary$quantity, c("2", "3", "any", "all"))
  expect_identical(r |> combtest_fast(weights = c(1, 1)),
                   combtest_fast(by_arm, weights = c(1, 1)))
  expect_identical(list(A = r) |> combtest_fast(weights = c(1, 1)),
                   combtest_fast(list(A.2 = by_arm[["2"]], A.3 = by_arm[["3"]]),
                                 weights = c(1, 1)))
  # One arm: one hypothesis named H1, as before
  expect_identical(by_arm[["2"]] |> combtest_fast(weights = c(1, 1)),
                   combtest_fast(list(H1 = by_arm[["2"]]), weights = c(1, 1)))
})

test_that("combtest_fast asks for weights when the looks are at calendar times", {
  d <- simdata_fast(nsim = 100, n = c(60, 60), a.time = c(0, 12), a.rate = 10,
                    e.median = list(12, 12), seed = 3)
  r <- analysis_fast(d, control = 1, time.looks = c(9, 30))
  expect_error(combtest_fast(r), "looks are at calendar times")
  x <- combtest_fast(r, weights = c(1, 1))
  expect_equal(attr(x, "info.frac"), c(0.5, 1))
})

test_that("Fisher critical values of two looks equal the closed form", {
  # With E_i = -log(p_i) independent standard exponential, the probability of
  # E_1 < b_1 and E_1 + v E_2 >= b_2 is exp(-b_2 / v) (1 - exp(-a b_1)) / a
  # with a = 1 - 1 / v (b_1 exp(-b_2) for v = 1), so that
  # c_2 = exp(-b_2) = ((alpha_2 - alpha_1) / g)^v with g = (1 - exp(-a b_1)) / a
  for (cs in list(list(a = c(0.005, 0.025), v = 1), list(a = c(0.008, 0.025), v = sqrt(7 / 3)),
                  list(a = c(0.01, 0.025), v = 3))) {
    b1 <- -log(cs$a[1])
    g <- if (cs$v == 1) b1 else -expm1(-(1 - 1 / cs$v) * b1) / (1 - 1 / cs$v)
    expect_equal(FastSurvival:::.fisher_crit(cs$a, c(1, cs$v)),
                 c(cs$a[1], ((cs$a[2] - cs$a[1]) / g)^cs$v), tolerance = 1e-12)
  }
})

test_that("Fisher critical values from an alpha spending equal those of rpact", {
  # rpact 5.0.0: getDesignFisher(kMax, alpha = 0.025, method = "userDefinedAlpha",
  # userAlphaSpending = a, informationRates = t)$criticalValues
  t1 <- c(0.3, 0.6, 1)
  a1 <- 0.025 * log(1 + (exp(1) - 1) * t1)
  crit1 <- c(0.0103933805460907, 0.00160282667768001, 0.00021117768595218)
  expect_equal(FastSurvival:::.fisher_crit(a1, sqrt(diff(c(0, t1)) / t1[1])), crit1,
               tolerance = 1e-8)
  t2 <- c(0.25, 0.5, 0.75, 1)
  a2 <- 0.025 * (1 - exp(2 * t2)) / (1 - exp(2))
  expect_equal(FastSurvival:::.fisher_crit(a2, rep(1, 4)),
               c(0.00253840810228879, 0.00070029696772167, 0.000270023928004548,
                 0.000129455656139044), tolerance = 1e-8)
  x <- data.frame(sim = 1L, look = 1:3, logrank.z = c(-1, -2, -3), n.event = c(30, 60, 100))
  r <- combtest_fast(x, bounds = data.frame(alpha.spent = a1, info.frac = t1),
                     combination = "fisher")
  expect_equal(r$bounds, crit1, tolerance = 1e-8)
  expect_identical(r$combination, "fisher")
  expect_equal(r$weights, sqrt(diff(c(0, t1))))
})

test_that("the Fisher closed test equals that of rpact", {
  # rpact 5.0.0: getClosedCombinationTestResults(getStageResults(design,
  # dataInput = getDataset(cumulativeEvents1 = c(40, 90, 150),
  # cumulativeLogRanks1 = c(2.1, 2.6, 3.3), cumulativeEvents2 = c(45, 95, NA),
  # cumulativeLogRanks2 = c(1.4, 1.9, NA), cumulativeEvents3 = c(38, NA, NA),
  # cumulativeLogRanks3 = c(0.3, NA, NA)), stage = 3, directionUpper = TRUE,
  # intersectionTest)) with the design of the test above (t1, a1)
  mk <- function(e, z) data.frame(sim = 1L, look = 1:3, logrank.z = -z, n.event = e)
  dat <- list(H1 = mk(c(40, 90, 150), c(2.1, 2.6, 3.3)), H2 = mk(c(45, 95, NA), c(1.4, 1.9, NA)),
              H3 = mk(c(38, NA, NA), c(0.3, NA, NA)))
  crit <- c(0.0103933805460907, 0.00160282667768001, 0.00021117768595218)
  sel <- list(c(TRUE, TRUE, FALSE), c(TRUE, FALSE, FALSE))
  names_int <- c("H1,H2,H3", "H1,H2", "H1,H3", "H2,H3", "H1", "H2", "H3")
  stage1 <- c(0.0535932616884497, 0.0357288411256331, 0.0357288411256331, 0.1615133184675421,
              0.0178644205628166, 0.0807566592337711, 0.3820885778110473)
  expected <- list(
    bonferroni = cbind(stage1,
                       c(0.005756164781400066, 0.003837443187600045, 0.001918721593800022,
                         0.015890378957930214, 0.000959360796900011, 0.007945189478965107, NA),
                       c(6.65147309571147e-05, 4.43431539714098e-05, 2.21715769857049e-05, NA,
                         1.10857884928525e-05, NA, NA)),
    simes = cbind(stage1,
                  c(0.005272736922881876, 0.003515157948587917, 0.001918721593800022,
                    0.015890378957930214, 0.000959360796900011, 0.007945189478965107, NA),
                  c(6.09285333467866e-05, 4.06190222311911e-05, 2.21715769857049e-05, NA,
                    1.10857884928525e-05, NA, NA)))
  rej <- cbind(rep(FALSE, 7), c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),
               c(TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE))
  for (test in names(expected)) {
    r <- combtest_fast(dat, bounds = crit, weights = sqrt(c(0.3, 0.3, 0.4)), selected = sel,
                       intersection = test, details = TRUE, combination = "fisher")
    it <- r$intersections
    expect_false("z" %in% names(it))
    for (k in 1:3) {
      m <- match(paste(names_int, k), paste(it$intersection, it$look))
      expect_equal(it$product[m], expected[[test]][, k], tolerance = 1e-8)
      expect_identical(it$rejected[m], rej[, k])
    }
    expect_identical(r$decisions$look, c(3L, NA, NA))
    expect_identical(r$bounds, crit)
  }
})

test_that("combtest_fast checks the arguments of the Fisher combination test", {
  x <- data.frame(sim = 1L, look = 1:2, logrank.z = c(-1, -2), n.event = c(50, 100))
  expect_error(combtest_fast(x, weights = c(1, 1), combination = "fisher"),
               "The Fisher combination test needs 'bounds'")
  for (b in list(c(0.01, 1.2), c(0.01, 0), c(0.01, NA), 0.01, data.frame(upper = c(3, 2)))) {
    expect_error(combtest_fast(x, bounds = b, weights = c(1, 1), combination = "fisher"),
                 "must be the critical values of the looks (2 numbers in (0, 1])", fixed = TRUE)
  }
  expect_error(combtest_fast(x, bounds = gsbound_fast(c(0.5, 1)), combination = "fisher"),
               "too large for the Fisher combination test")
  expect_error(combtest_fast(x, bounds = data.frame(alpha.spent = c(0.02, 0.01)), weights = c(1, 1),
                             combination = "fisher"), "must increase at every look")
  expect_identical(combtest_fast(x, bounds = c(3, 2), weights = c(1, 1))$combination, "normal")
})

test_that("details = FALSE gives the decisions of details = TRUE (three hypotheses)", {
  # Without details, an intersection is not computed for the trials in which
  # each of its hypotheses belongs to an intersection not rejected at any
  # look; with details, every intersection is computed
  set.seed(11)
  nsim <- 400
  mk <- function(shift) {
    z1 <- rnorm(nsim, shift)
    z2 <- (z1 + rnorm(nsim, shift)) / sqrt(2)
    data.frame(sim = rep(seq_len(nsim), each = 2), look = rep(1:2, nsim),
               logrank.z = -as.vector(rbind(z1, z2)), n.event = rep(c(100, 200), nsim))
  }
  dat <- list(H1 = mk(1.5), H2 = mk(2.5), H3 = mk(0))
  b <- gsbound_fast(c(0.5, 1), sf.eff = "Pocock")
  for (it in c("bonferroni", "simes", "sidak", "dunnett")) {
    a <- combtest_fast(dat, bounds = b, intersection = it)$decisions
    d <- combtest_fast(dat, bounds = b, intersection = it, details = TRUE)$decisions
    expect_identical(a, d, label = it)
  }
})
