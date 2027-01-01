(* Tests for the additions to sml-distrib: logPdf, sf, quantile, moments,
   sampleN, the fast binomial sampler and the twelve further distributions.

   Reference values (the `ref...` tables and the entropies quoted below) were
   computed for this file with mpmath at 50 significant digits from the
   textbook definitions: the normal cdf, the regularised incomplete gamma and
   beta functions, exact binomial coefficients, and numerical quadrature for
   the entropies. *)

(* One distribution with its parameters applied. *)
functor ContPack (C : CONTINUOUS) =
struct
  fun pack (p : C.param) =
    let
      val ms = List.map (fn f => f p)
                 [C.mean, C.variance, C.skewness, C.kurtosis, C.entropy, C.mode]
      fun m i = List.nth (ms, i)
    in
      { pdf = C.pdf p, logPdf = C.logPdf p, cdf = C.cdf p, sf = C.sf p,
        quantile = C.quantile p, sample = C.sample p, sampleN = C.sampleN p,
        mean = m 0, variance = m 1, skewness = m 2, kurtosis = m 3,
        entropy = m 4, mode = m 5, support = C.support p }
    end
  (* every entry point, for checking that a bad parameter is refused *)
  fun calls (p : C.param) (s : C.rng) : (unit -> unit) list =
    [ fn () => ignore (C.pdf p 0.5), fn () => ignore (C.logPdf p 0.5),
      fn () => ignore (C.cdf p 0.5), fn () => ignore (C.sf p 0.5),
      fn () => ignore (C.quantile p 0.5), fn () => ignore (C.sample p s),
      fn () => ignore (C.sampleN p 0 s), fn () => ignore (C.mean p),
      fn () => ignore (C.variance p), fn () => ignore (C.skewness p),
      fn () => ignore (C.kurtosis p), fn () => ignore (C.entropy p),
      fn () => ignore (C.mode p), fn () => ignore (C.support p) ]
end

functor DiscPack (C : DISCRETE) =
struct
  fun pack (p : C.param) =
    let
      val ms = List.map (fn f => f p)
                 [C.mean, C.variance, C.skewness, C.kurtosis, C.entropy]
      fun m i = List.nth (ms, i)
    in
      { pdf = C.pdf p, logPdf = C.logPdf p, cdf = C.cdf p, sf = C.sf p,
        quantile = C.quantile p, sample = C.sample p, sampleN = C.sampleN p,
        mean = m 0, variance = m 1, skewness = m 2, kurtosis = m 3,
        entropy = m 4, mode = C.mode p, support = C.support p }
    end
  fun calls (p : C.param) (s : C.rng) : (unit -> unit) list =
    [ fn () => ignore (C.pdf p 1), fn () => ignore (C.logPdf p 1),
      fn () => ignore (C.cdf p 1), fn () => ignore (C.sf p 1),
      fn () => ignore (C.quantile p 0.5), fn () => ignore (C.sample p s),
      fn () => ignore (C.sampleN p 0 s), fn () => ignore (C.mean p),
      fn () => ignore (C.variance p), fn () => ignore (C.skewness p),
      fn () => ignore (C.kurtosis p), fn () => ignore (C.entropy p),
      fn () => ignore (C.mode p), fn () => ignore (C.support p) ]
end

functor ExtTestsFn (structure D : DISTRIB
                    structure R : RANDOM
                    sharing type D.rng = R.state
                    (* prefix for check names; "" runs the deterministic
                       tables as well as the sampler checks *)
                    val tag : string) =
struct
  open Harness

  structure CNormal = ContPack (D.Normal)
  structure CGamma = ContPack (D.Gamma)
  structure CBeta = ContPack (D.Beta)
  structure CUniform = ContPack (D.Uniform)
  structure CExponential = ContPack (D.Exponential)
  structure CLogNormal = ContPack (D.LogNormal)
  structure CChiSquare = ContPack (D.ChiSquare)
  structure CStudentT = ContPack (D.StudentT)
  structure CFDist = ContPack (D.FDist)
  structure KPoisson = DiscPack (D.Poisson)
  structure KBinomial = DiscPack (D.Binomial)
  structure KBernoulli = DiscPack (D.Bernoulli)
  structure KGeometric = DiscPack (D.Geometric)
  structure KNegBinomial = DiscPack (D.NegBinomial)
  structure KHypergeometric = DiscPack (D.Hypergeometric)
  structure KDiscreteUniform = DiscPack (D.DiscreteUniform)
  structure KCategorical = DiscPack (D.Categorical)

  val nan = Real.posInf - Real.posInf
  val inf = Real.posInf
  val seed0 = R.seed (Word64.fromInt 20260101)
  (* read through refs so that no compiler folds them into a call *)
  val maxIntRef = ref (valOf Int.maxInt)
  val minIntRef = ref (valOf Int.minInt)

  fun named name = if tag = "" then name else tag ^ ": " ^ name

  (* |actual - expected| <= tol * |expected|, or the same value (for 0 and
     the infinities) *)
  fun close tol (expected, actual) =
    Real.== (expected, actual)
    orelse Real.abs (actual - expected) <= tol * Real.abs expected
  fun near tol (expected, actual) = Real.abs (actual - expected) <= tol
  (* p = exp l, as closely as l and the log p came from determine it: an error
     relative to l is that many times larger in p. Below 1e-290 p may be
     subnormal and only its size is checked. *)
  fun expOf l p =
    close (1E~12 * (1.0 + Real.abs l)) (p, Math.exp l)
    orelse (p < 1E~290 andalso Math.exp l < 1E~290)
  fun isDomain (thunk : unit -> unit) =
    (thunk (); false) handle D.Domain _ => true | _ => false
  fun checkDomain name thunk = check (named name) (isDomain thunk)
  (* true when f runs to completion: no exception of any kind *)
  fun total (thunk : unit -> unit) = (thunk (); true) handle _ => false

  fun upto (a, b) = if a > b then [] else List.tabulate (b - a + 1, fn i => a + i)
  fun sumInts f (a, b) =
    let fun go (i, acc) = if i > b then acc else go (i + 1, acc + f i)
    in go (a, 0.0) end

  (* Upper 1e-4 point of chi-square with df degrees of freedom, by the
     Wilson-Hilferty approximation. *)
  fun chiCrit df =
    let val d = real df
        val t = 1.0 - 2.0 / (9.0 * d) + 3.719 * Math.sqrt (2.0 / (9.0 * d))
    in d * t * t * t end

  (* ---------------- reference tables ---------------- *)

  (* rows of (x, ln pdf x, cdf x, sf x) *)
  fun contTable name tol (c : { pdf : real -> real, logPdf : real -> real,
                                cdf : real -> real, sf : real -> real }) rows =
    let
      fun row (i, (x, lp, cd, s)) =
        let val n = named (name ^ " row " ^ Int.toString i)
        in
          check (n ^ " logPdf") (near (tol * (1.0 + Real.abs lp)) (lp, #logPdf c x));
          check (n ^ " pdf")
                (close (tol * (1.0 + Real.abs lp)) (Math.exp lp, #pdf c x));
          check (n ^ " cdf") (close tol (cd, #cdf c x));
          check (n ^ " sf") (close tol (s, #sf c x))
        end
      fun go (_, []) = ()
        | go (i, r :: rs) = (row (i, r); go (i + 1, rs))
    in go (1, rows) end

  fun discTable name tol (c : { pdf : int -> real, logPdf : int -> real,
                                cdf : int -> real, sf : int -> real }) rows =
    let
      fun row (i, (k, lp, cd, s)) =
        let val n = named (name ^ " row " ^ Int.toString i)
        in
          check (n ^ " logPdf") (near (tol * (1.0 + Real.abs lp)) (lp, #logPdf c k));
          check (n ^ " pdf")
                (close (tol * (1.0 + Real.abs lp)) (Math.exp lp, #pdf c k));
          check (n ^ " cdf") (close tol (cd, #cdf c k));
          check (n ^ " sf") (close tol (s, #sf c k))
        end
      fun go (_, []) = ()
        | go (i, r :: rs) = (row (i, r); go (i + 1, rs))
    in go (1, rows) end

  fun sel { pdf, logPdf, cdf, sf, quantile, sample, sampleN, mean, variance,
            skewness, kurtosis, entropy, mode, support } =
    { pdf = pdf, logPdf = logPdf, cdf = cdf, sf = sf }

  fun tables () =
  let
    val refNormal01 = [
      (~37.0, ~685.4189385332047, 5.725571222524577E~300, 1.0),
      (~20.0, ~200.91893853320468, 2.7536241186062337E~89, 1.0),
      (~8.0, ~32.918938533204674, 6.220960574271784E~16, 0.9999999999999993),
      (~3.0, ~5.418938533204673, 0.0013498980316300946, 0.9986501019683699),
      (~1.0, ~1.4189385332046727, 0.15865525393145705, 0.8413447460685429),
      (~0.25, ~0.9501885332046728, 0.4012936743170763, 0.5987063256829237),
      (0.0, ~0.9189385332046728, 0.5, 0.5),
      (0.5, ~1.0439385332046727, 0.6914624612740131, 0.3085375387259869),
      (1.0, ~1.4189385332046727, 0.8413447460685429, 0.15865525393145705),
      (2.5, ~4.043938533204673, 0.9937903346742238, 0.006209665325776135),
      (6.0, ~18.918938533204674, 0.9999999990134123, 9.86587645037698E~10),
      (9.0, ~41.418938533204674, 1.0, 1.1285884059538405E~19),
      (20.0, ~200.91893853320468, 1.0, 2.7536241186062337E~89),
      (37.0, ~685.4189385332047, 1.0, 5.725571222524577E~300)
    ]
    val refNormalB = [
      (~30.0, ~125.64333571376461, 3.4340657492721406E~56, 1.0),
      (~4.0, ~5.393335713764618, 0.002979763235054557, 0.9970202367649454),
      (0.0, ~1.893335713764618, 0.2266273523768682, 0.7733726476231318),
      (1.5, ~1.612085713764618, 0.5, 0.5),
      (3.0, ~1.893335713764618, 0.7733726476231318, 0.2266273523768682),
      (10.0, ~10.643335713764618, 0.9999893114742251, 1.068852577493442E~5),
      (60.0, ~429.3933357137646, 1.0, 2.2451311768291082E~188)
    ]
    val refGamma2 = [
      (1.0E~8, ~18.420680753952364, 4.999999966666667E~17, 1.0),
      (0.1, ~2.4025850929940455, 0.004678840160444469, 0.9953211598395555),
      (1.0, ~1.0, 0.26424111765711533, 0.7357588823428847),
      (2.0, ~1.3068528194400546, 0.5939941502901619, 0.40600584970983805),
      (5.0, ~3.3905620875658995, 0.9595723180054871, 0.040427681994512805),
      (20.0, ~17.00426772644601, 0.9999999567157739, 4.3284226071209714E~8),
      (45.0, ~41.19333751022968, 1.0, 1.3167585470527211E~18),
      (700.0, ~693.4489196649566, 1.0, 6.911633257175599E~302)
    ]
    val refGammaHalf = [
      (1.0E~10, 10.39125437767814, 6.5147001586332135E~6, 0.9999934852998413),
      (0.01, 1.1775806724019575, 0.06507468835788272, 0.9349253116421172),
      (0.5, ~0.9417641636454489, 0.43629713834922695, 0.563702861650773),
      (1.5, ~1.824403641312837, 0.6826894921370859, 0.3173105078629141),
      (4.0, ~3.1481516011520334, 0.8975295651402506, 0.10247043485974942),
      (30.0, ~12.822269778089833, 0.999992255783569, 7.744216431044084E~6),
      (300.0, ~103.97356232458685, 1.0, 2.088487583762545E~45),
      (2000.0, ~671.5887889836964, 1.0, 6.448979236054969E~292)
    ]
    val refGamma1e5 = [
      (98000.0, ~26.92593114365044, 9.690835158160487E~11, 0.9999999999030916),
      (99500.0, ~7.924571911627781, 0.05674182321279226, 0.9432581767872077),
      (100000.0, ~6.67540209902312, 0.5004205221103651, 0.4995794778896348),
      (100400.0, ~7.477267166547358, 0.8969356187469937, 0.10306438125300638),
      (102000.0, ~26.432475108347997, 0.9999999998349394, 1.6506061359362835E~10),
      (104000.0, ~84.64330748404677, 1.0, 4.48820682969592E~36)
    ]
    val refBeta23 = [
      (1.0E~9, ~18.238359189158412, 5.999999992E~18, 1.0),
      (0.01, ~2.140364207907094, 0.00059203, 0.99940797),
      (0.2, 0.42918163472548043, 0.1808, 0.8192),
      (0.4, 0.5469646703818639, 0.5248, 0.4752),
      (0.5, 0.4054651081081644, 0.6875, 0.3125),
      (0.75, ~0.5753641449035618, 0.94921875, 0.05078125),
      (0.99, ~6.735484058041684, 0.99999603, 3.97E~6),
      (0.999999, ~25.146115466141048, 1.0, 3.999997E~18)
    ]
    val refBetaSmall = [
      (1.0E~12, 12.158404041773542, 3.8137988175100195E~7, 0.9999996186201182),
      (0.001, 1.797521498549774, 0.012063307457636103, 0.9879366925423639),
      (0.3, ~0.7876139060744649, 0.22764814582536982, 0.7723518541746301),
      (0.6, ~0.7144756554028705, 0.36380248063895854, 0.6361975193610414),
      (0.9, 0.12251256138296523, 0.566589573798243, 0.43341042620175696),
      (0.9999, 5.250698765290822, 0.9237232608582717, 0.0762767391417283)
    ]
    val refBetaBig = [
      (0.2, ~61.62236678535857, 1.963171511571775E~30, 1.0),
      (0.3, ~7.020464380654212, 2.9984629869497987E~6, 0.9999970015370131),
      (0.36, 2.7772139145843426, 0.19080907125558672, 0.8091909287444132),
      (0.375, 3.1484434940999213, 0.5024283443280131, 0.49757165567198697),
      (0.4, 2.075286048626392, 0.9270784080074681, 0.07292159199253187),
      (0.45, ~6.1262634079402085, 0.9999914189333932, 8.581066606886373E~6),
      (0.55, ~46.26040250037044, 1.0, 1.4207935773581066E~23)
    ]
    val refUniform = [
      (~2.0, ~1.6094379124341003, 0.0, 1.0),
      (~1.5, ~1.6094379124341003, 0.1, 0.9),
      (0.0, ~1.6094379124341003, 0.4, 0.6),
      (1.0, ~1.6094379124341003, 0.6, 0.4),
      (2.75, ~1.6094379124341003, 0.95, 0.05),
      (3.0, ~1.6094379124341003, 1.0, 0.0)
    ]
    val refExponential = [
      (0.0, 0.9162907318741551, 0.0, 1.0),
      (1.0E~18, 0.9162907318741551, 2.5E~18, 1.0),
      (1.0E~5, 0.916265731874155, 2.499968750260415E~5, 0.9999750003124974),
      (0.1, 0.6662907318741551, 0.22119921692859512, 0.7788007830714049),
      (0.4, ~0.08370926812584494, 0.6321205588285577, 0.36787944117144233),
      (1.0, ~1.583709268125845, 0.9179150013761012, 0.0820849986238988),
      (10.0, ~24.083709268125844, 0.9999999999861121, 1.3887943864964021E~11),
      (200.0, ~499.08370926812586, 1.0, 7.124576406741286E~218),
      (280.0, ~699.0837092681259, 1.0, 9.85967654375977E~305)
    ]
    val refLogNormal = [
      (1.0E~11, ~568.2878047852146, 3.4150828296855215E~260, 1.0),
      (0.01, ~19.192986388455186, 4.986432222185064E~12, 0.9999999999950135),
      (0.5, ~1.2035316752846326, 0.05582021592253323, 0.9441797840774667),
      (1.0, ~0.8534786829751141, 0.2524925375469229, 0.7475074624530771),
      (1.6, ~1.1020598964505628, 0.4840484920830165, 0.5159515079169835),
      (3.0, ~2.0483902357716435, 0.787608193817726, 0.21239180618227402),
      (10.0, ~5.822119791510806, 0.9918793347936188, 0.008120665206381193),
      (1000.0, ~44.036191931133644, 1.0, 6.501041715716514E~18),
      (10000000000.0, ~474.69173860660385, 1.0, 1.741640533914322E~198)
    ]
    val refChiSquare = [
      (1.0E~6, ~11.490239863432624, 5.845400358162107E~12, 0.9999999999941546),
      (0.1, ~2.905545264704953, 0.003184413836670892, 0.9968155861633291),
      (1.0, ~1.6286064449594186, 0.135531503618417, 0.864468496381583),
      (3.0, ~1.8046472284583364, 0.5233354681948329, 0.4766645318051671),
      (7.0, ~3.1691738331679336, 0.8988974697143576, 0.10110253028564245),
      (15.0, ~6.597568794132761, 0.997007806566244, 0.0029921934337559975),
      (40.0, ~18.361946854373965, 0.9999999780041515, 2.1995848433133092E~8),
      (150.0, ~72.37062997438723, 1.0, 7.501912914129007E~32),
      (1300.0, ~645.7510167873722, 1.0, 7.168484482861619E~281)
    ]
    val refStudentT5 = [
      (~1000000.0, ~79.03336919955306, 9.49016724546068E~30, 1.0),
      (~40.0, ~18.28294295844477, 9.205981085886477E~8, 0.9999999079401891),
      (~6.0, ~7.281022051865347, 0.0009230691447970072, 0.999076930855203),
      (~2.0, ~2.731979583761081, 0.05096973941492918, 0.9490302605850708),
      (~0.3, ~1.022139343439717, 0.38812452113163726, 0.6118754788683628),
      (0.0, ~0.9686195890547241, 0.5, 0.5),
      (1.0E~9, ~0.9686195890547241, 0.5000000003796067, 0.4999999996203933),
      (0.7, ~1.2490906183167407, 0.7424255258425918, 0.2575744741574082),
      (2.5, ~3.4014102377037103, 0.9727549503288119, 0.02724504967118812),
      (9.0, ~9.503347740512947, 0.999858660012878, 0.00014133998712194854),
      (300.0, ~30.363167361726838, 0.999999999996095, 3.904953728961104E~12),
      (1.0E30, ~410.60562259068064, 1.0, 9.490167245562361E~150)
    ]
    val refStudentTHalf = [
      (~100000000.0, ~29.461414427260017, 3.207009754142229E~5, 0.9999679299024585),
      (~3.0, ~3.5188621602863397, 0.18365407799297173, 0.8163459220070283),
      (0.0, ~1.3105329259115095, 0.5, 0.5),
      (0.2, ~1.3682537067636058, 0.552899617732756, 0.447100382267244),
      (5.0, ~4.259402150454754, 0.8570042984205706, 0.1429957015794294),
      (100000.0, ~19.09978150882431, 0.998985854469861, 0.0010141455301389997),
      (1.0E100, ~347.2181572604383, 1.0, 3.207009754142229E~51)
    ]
    val refStudentTBig = [
      (~12.0, ~72.91382727563143, 1.785842562382545E~33, 1.0),
      (~3.0, ~5.418923033305922, 0.0013499312707108985, 0.9986500687292891),
      (~1.0E~5, ~0.9189387832546728, 0.49999601057819343, 0.5000039894218066),
      (0.0, ~0.9189387832046727, 0.5, 0.5),
      (1.0, ~1.4189390332045895, 0.841344625083211, 0.15865537491678908),
      (5.0, ~13.418795035652543, 0.9999997133001065, 2.866998935445371E~7),
      (9.0, ~41.41733912013263, 1.0, 1.13048651674643E~19)
    ]
    val refFDist = [
      (1.0E~10, ~32.25035559460357, 3.9437421962207764E~25, 1.0),
      (0.01, ~4.654677564584496, 3.8454925386371346E~5, 0.9999615450746137),
      (0.3, ~0.5186942089068807, 0.09642358125256509, 0.9035764187474349),
      (1.0, ~0.6721861006185513, 0.5418033004857533, 0.45819669951424674),
      (2.0, ~1.8240127588464814, 0.849073920907063, 0.15092607909293698),
      (5.0, ~4.868518064965472, 0.9895187660229546, 0.010481233977045343),
      (40.0, ~16.587536829681916, 0.9999995523818453, 4.4761815466217707E~7),
      (10000.0, ~54.744517290903005, 1.0, 2.7972644680840676E~21),
      (1.0E30, ~473.81296446058013, 1.0, 2.80215936E~177)
    ]
    val refFDistSmall = [
      (1.0E~20, 32.77281984661428, 6.8409246539055066E~6, 0.9999931590753461),
      (0.001, 3.414526633150082, 0.12164264602788763, 0.8783573539721123),
      (1.0, ~2.053638620748181, 0.6453748347350841, 0.3546251652649159),
      (100.0, ~8.755950887348995, 0.9786400383423971, 0.021359961657602924),
      (100000000.0, ~32.90353559154493, 0.9999993159075434, 6.840924565950763E~7)
    ]
    val refPoisson3 = [
      (0, ~3.5, 0.0301973834223185, 0.9698026165776815),
      (1, ~2.247237031504632, 0.13588822540043324, 0.8641117745995668),
      (3, ~1.533470563741951, 0.536632667900785, 0.463367332099215),
      (4, ~1.6670019563664737, 0.7254449533096046, 0.2745550466903954),
      (8, ~4.082499154782306, 0.9901263419438951, 0.009873658056104814),
      (20, ~20.780357090846124, 0.9999999998130816, 1.869183620178483E~10),
      (60, ~116.96239531394951, 1.0, 9.723588631517525E~53),
      (150, ~420.60566057511846, 1.0, 5.1108038171062884E~185)
    ]
    val refPoisson1e4 = [
      (9000, ~57.22679680018639, 1.3896350906594243E~24, 1.0),
      (9800, ~7.527484157244768, 0.02274922201089486, 0.9772507779891051),
      (10000, ~5.524117052526095, 0.5026595812190077, 0.4973404187809924),
      (10050, ~5.651402967764934, 0.693656310085737, 0.306343689914263),
      (10400, ~13.439143882715396, 0.9999655943430839, 3.4405656916171295E~5),
      (11500, ~112.85633425108217, 1.0, 6.4391810735134635E~49)
    ]
    val refBinomial20 = [
      (0, ~7.133498878774647, 0.00079792266297612, 0.9992020773370239),
      (1, ~4.98506446560786, 0.007637259774200006, 0.9923627402258),
      (5, ~1.7211348465801182, 0.4163708294474814, 0.5836291705525186),
      (6, ~1.6521419750931667, 0.608009812200924, 0.391990187799076),
      (10, ~3.4796861680442293, 0.9828551835687416, 0.017144816431258435),
      (15, ~10.194113450452154, 0.9999944497469218, 5.55025307829876E~6),
      (19, ~20.236425952577527, 0.9999999999651321, 3.486784401E~11),
      (20, ~24.07945608651872, 1.0, 0.0)
    ]
    val refBinomial2000 = [
      (0, ~20.10067170700288, 1.8637566029922667E~9, 0.9999999981362434),
      (5, ~9.864254156919673, 6.787349452356077E~5, 0.9999321265054765),
      (20, ~2.415946242622325, 0.559093331998649, 0.44090666800135103),
      (21, ~2.4647364067917565, 0.6441245850773637, 0.35587541492263636),
      (40, ~10.582600199803815, 0.9999772380198402, 2.276198015977947E~5),
      (80, ~54.91254850005828, 1.0, 4.441993422767165E~25),
      (300, ~556.9083065717979, 1.0, 8.307016413020898E~244)
    ]
    val refBinomial1e6 = [
      (497000, ~25.133636882870086, 9.925748819615104E~10, 0.9999999990074251),
      (499500, ~7.633546464960315, 0.15889734568165276, 0.8411026543183472),
      (500000, ~7.133546881626865, 0.5003989421806658, 0.4996010578193341),
      (500700, ~8.113546221760142, 0.9193929802534574, 0.08060701974654264),
      (503000, ~25.133636882870086, 0.9999999990195758, 9.804242129243372E~10)
    ]
    val refGeometric = [
      (0, ~2.0794415416798357, 0.125, 0.875),
      (1, ~2.2129729343043585, 0.234375, 0.765625),
      (5, ~2.747098504802449, 0.5512046813964844, 0.4487953186035156),
      (20, ~4.750069394170288, 0.939442336072811, 0.06055766392718898),
      (100, ~15.432580804132098, 0.999998610644594, 1.3893554059925662E~6),
      (1000, ~135.61083416620247, 1.0, 8.913762845981389E~59),
      (5000, ~669.736404664293, 1.0, 9.600042696631254E~291)
    ]
    val refNegBinomial = [
      (0, ~4.023594781085251, 0.01788854381999832, 0.9821114561800017),
      (1, ~3.3304476005253054, 0.05366563145999495, 0.9463343685400051),
      (4, ~2.7163436273058132, 0.22997511934989837, 0.7700248806501017),
      (9, ~2.8263966169002863, 0.5569748153151203, 0.44302518468487967),
      (10, ~2.909778225839337, 0.6114626278333386, 0.3885373721666614),
      (25, ~4.985480828517431, 0.9642165954997293, 0.035783404500270746),
      (80, ~15.563477359188507, 0.9999992374603118, 7.625396881871129E~7),
      (400, ~84.57382165081945, 1.0, 7.589324052153617E~37),
      (3000, ~661.7287553815576, 1.0, 1.651953253554735E~287)
    ]
    val refHypergeometric = [
      (0, ~12.225189870376315, 4.905321751921423E~6, 0.9999950946782481),
      (1, ~9.006314045508116, 0.000127538365549957, 0.9998724616344501),
      (4, ~3.4506187992662967, 0.041245936924550836, 0.9587540630754492),
      (7, ~1.5287098023105266, 0.502614683427375, 0.497385316572625),
      (8, ~1.538760138164028, 0.7172617526479526, 0.2827382473520474),
      (12, ~4.696734517189273, 0.9978982064295507, 0.0021017935704492493),
      (17, ~17.011569884305672, 0.9999999994803409, 5.196590658320274E~10),
      (18, ~21.377848162011414, 1.0, 0.0)
    ]
    val refHypergeometricBig = [
      (150, ~20.51569517472003, 2.8799319825158844E~9, 0.999999997120068),
      (200, ~4.3131782125831295, 0.09013776576974612, 0.9098622342302539),
      (216, ~3.3705652860171202, 0.5190885533627443, 0.48091144663725577),
      (230, ~4.106624893355542, 0.8938411462705279, 0.10615885372947213),
      (280, ~17.963722908417523, 0.9999999729640967, 2.7035903305468344E~8)
    ]
    val refNormalQuantile = [
      (1.0E~300, ~37.0470962993612),
      (1.0E~100, ~21.273453560965326),
      (1.0E~20, ~9.262340089798407),
      (1.0E~10, ~6.361340902404057),
      (0.001, ~3.0902323061678136),
      (0.025, ~1.9599639845400543),
      (0.1, ~1.2815515655446004),
      (0.3, ~0.5244005127080408),
      (0.5, 0.0),
      (0.6, 0.2533471031357997),
      (0.9, 1.2815515655446006),
      (0.975, 1.9599639845400538),
      (0.999, 3.090232306167813),
      (0.999999999, 5.9978070196016375)
    ]
    val () = section (named "reference tables: continuous")
    val () = contTable "Normal(0,1)" 1E~11 (sel (CNormal.pack { mu = 0.0, sigma = 1.0 })) refNormal01
    val () = contTable "Normal(1.5,2)" 1E~11 (sel (CNormal.pack { mu = 1.5, sigma = 2.0 })) refNormalB
    val () = contTable "Gamma(2,1)" 1E~11 (sel (CGamma.pack { shape = 2.0, scale = 1.0 })) refGamma2
    val () = contTable "Gamma(0.5,3)" 1E~11 (sel (CGamma.pack { shape = 0.5, scale = 3.0 })) refGammaHalf
    val () = contTable "Gamma(1e5,1)" 1E~9 (sel (CGamma.pack { shape = 1E5, scale = 1.0 })) refGamma1e5
    val () = contTable "Beta(2,3)" 1E~10 (sel (CBeta.pack { alpha = 2.0, beta = 3.0 })) refBeta23
    val () = contTable "Beta(0.5,0.25)" 1E~10 (sel (CBeta.pack { alpha = 0.5, beta = 0.25 })) refBetaSmall
    val () = contTable "Beta(300,500)" 1E~10 (sel (CBeta.pack { alpha = 300.0, beta = 500.0 })) refBetaBig
    val () = contTable "Uniform(-2,3)" 1E~14 (sel (CUniform.pack { lo = ~2.0, hi = 3.0 })) refUniform
    val () = contTable "Exponential(2.5)" 1E~14 (sel (CExponential.pack { rate = 2.5 })) refExponential
    val () = contTable "LogNormal(0.5,0.75)" 1E~11 (sel (CLogNormal.pack { mu = 0.5, sigma = 0.75 })) refLogNormal
    val () = contTable "ChiSquare(3.5)" 1E~11 (sel (CChiSquare.pack { df = 3.5 })) refChiSquare
    val () = contTable "StudentT(5)" 1E~10 (sel (CStudentT.pack { df = 5.0 })) refStudentT5
    val () = contTable "StudentT(0.5)" 1E~10 (sel (CStudentT.pack { df = 0.5 })) refStudentTHalf
    val () = contTable "StudentT(1e6)" 1E~8 (sel (CStudentT.pack { df = 1E6 })) refStudentTBig
    val () = contTable "FDist(5,12)" 1E~10 (sel (CFDist.pack { d1 = 5.0, d2 = 12.0 })) refFDist
    val () = contTable "FDist(0.5,1.5)" 1E~10 (sel (CFDist.pack { d1 = 0.5, d2 = 1.5 })) refFDistSmall

    val () = section (named "reference tables: discrete")
    val () = discTable "Poisson(3.5)" 1E~11 (sel (KPoisson.pack { lambda = 3.5 })) refPoisson3
    val () = discTable "Poisson(1e4)" 1E~9 (sel (KPoisson.pack { lambda = 1E4 })) refPoisson1e4
    val () = discTable "Binomial(20,0.3)" 1E~11 (sel (KBinomial.pack { n = 20, p = 0.3 })) refBinomial20
    val () = discTable "Binomial(2000,0.01)" 1E~10 (sel (KBinomial.pack { n = 2000, p = 0.01 })) refBinomial2000
    val () = discTable "Binomial(1e6,0.5)" 1E~8 (sel (KBinomial.pack { n = 1000000, p = 0.5 })) refBinomial1e6
    val () = discTable "Geometric(0.125)" 1E~12 (sel (KGeometric.pack { p = 0.125 })) refGeometric
    val () = discTable "NegBinomial(2.5,0.2)" 1E~10 (sel (KNegBinomial.pack { r = 2.5, p = 0.2 })) refNegBinomial
    val () = discTable "Hypergeometric(60,25,18)" 1E~11
               (sel (KHypergeometric.pack { total = 60, successes = 25, draws = 18 })) refHypergeometric
    val () = discTable "Hypergeometric(5000,1200,900)" 1E~9
               (sel (KHypergeometric.pack { total = 5000, successes = 1200, draws = 900 })) refHypergeometricBig

    val () = section (named "Normal quantile (AS 241)")
    val std : D.Normal.param = { mu = 0.0, sigma = 1.0 }
    val () =
      List.app
        (fn (i, (q, z)) =>
           check (named ("N(0,1) quantile row " ^ Int.toString i))
                 (close 4E~15 (z, D.Normal.quantile std q) orelse
                  near 1E~16 (z, D.Normal.quantile std q)))
        (ListPair.zip (upto (1, length refNormalQuantile), refNormalQuantile))
    val () = check (named "Normal(3,0.5) quantile scales")
               (close 1E~15 (3.0 + 0.5 * 1.2815515655446004,
                             D.Normal.quantile { mu = 3.0, sigma = 0.5 } 0.9))
  in () end

  (* ---------------- generic checks: continuous ---------------- *)

  type cont = { pdf : real -> real, logPdf : real -> real, cdf : real -> real,
                sf : real -> real, quantile : real -> real,
                sample : D.rng -> real * D.rng,
                sampleN : int -> D.rng -> real list * D.rng,
                mean : real, variance : real, skewness : real,
                kurtosis : real, entropy : real, mode : real,
                support : real * real }

  val qGrid = [ 1E~12, 1E~6, 1E~3, 0.02, 0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9,
                0.98, 0.999, 0.999999 ]

  (* cdf (quantile q) = q, measured on whichever tail is the smaller; then
     monotonicity, range, and sf + cdf = 1 at the quantiles themselves *)
  fun contShape name tol (c : cont) =
    let
      val xs = List.map (#quantile c) qGrid
      (* Either the tail probability at x matches, or the wanted value lies
         between those at the two reals next to x: where the cdf is steep in
         units of the spacing of the reals, nothing closer exists. *)
      fun trip (q, x) =
        let
          val below = Real.nextAfter (x, Real.negInf)
          val above = Real.nextAfter (x, Real.posInf)
        in
          if q <= 0.5 then
            close tol (q, #cdf c x) orelse
            (#cdf c below * (1.0 - tol) <= q andalso q <= #cdf c above * (1.0 + tol))
          else
            close tol (1.0 - q, #sf c x) orelse
            (#sf c above * (1.0 - tol) <= 1.0 - q andalso
             1.0 - q <= #sf c below * (1.0 + tol))
        end
      fun increasing (a :: (rest as b :: _)) = a < b andalso increasing rest
        | increasing _ = true
      fun nondecreasing (a :: (rest as b :: _)) =
            (* a few ulp of slack for the system's exp and ln *)
            a <= b * (1.0 + 1E~14) andalso nondecreasing rest
        | nondecreasing _ = true
      val (lo, hi) = #support c
    in
      check (named (name ^ " cdf (quantile q) = q"))
            (ListPair.all trip (qGrid, xs));
      check (named (name ^ " quantile increasing")) (increasing xs);
      check (named (name ^ " cdf non-decreasing, in [0,1]"))
            (nondecreasing (List.map (#cdf c) xs) andalso
             List.all (fn x => #cdf c x >= 0.0 andalso #cdf c x <= 1.0) xs);
      check (named (name ^ " sf non-increasing, in [0,1]"))
            (nondecreasing (List.rev (List.map (#sf c) xs)) andalso
             List.all (fn x => #sf c x >= 0.0 andalso #sf c x <= 1.0) xs);
      check (named (name ^ " cdf + sf = 1"))
            (List.all (fn x => near 1E~11 (1.0, #cdf c x + #sf c x)) xs);
      check (named (name ^ " exp logPdf = pdf"))
            (List.all (fn x => expOf (#logPdf c x) (#pdf c x)) xs);
      check (named (name ^ " quantile 0 and 1 are the support"))
            (Real.== (#quantile c 0.0, lo) andalso Real.== (#quantile c 1.0, hi));
      check (named (name ^ " cdf and sf at the ends of the support"))
            (Real.== (#cdf c lo, 0.0) andalso Real.== (#sf c lo, 1.0) andalso
             Real.== (#cdf c hi, 1.0) andalso Real.== (#sf c hi, 0.0));
      check (named (name ^ " NaN in, NaN out"))
            (List.all (fn f => Real.isNan (f nan))
                      [#pdf c, #logPdf c, #cdf c, #sf c]);
      check (named (name ^ " quantile refuses q outside [0,1]"))
            (List.all (fn q => isDomain (fn () => ignore (#quantile c q)))
                      [~1E~9, 1.000001, nan, inf])
    end

  (* Composite Simpson over [a, b] with 2 m intervals. *)
  fun simpson m (f : real -> real) (a, b) =
    let
      val h = (b - a) / real (2 * m)
      fun go (i, acc) =
        if i >= 2 * m then acc
        else go (i + 1, acc + (if i mod 2 = 1 then 4.0 else 2.0)
                              * f (a + real i * h))
    in (f a + f b + go (1, 0.0)) * h / 3.0 end

  (* the moments and the entropy against integrals of the pdf *)
  fun contMoments name tol (c : cont) =
    let
      val (lo, hi) = #support c
      val a = if Real.isFinite lo then lo else #quantile c 1E~15
      val b = if Real.isFinite hi then hi else #quantile c (1.0 - 1E~15)
      val int = fn f => simpson 4000 f (a, b)
      val m = int (fn x => x * #pdf c x)
      fun cm j = int (fn x => Math.pow (x - m, real j) * #pdf c x)
      val v = cm 2
      val h = int (fn x => let val p = #pdf c x
                           in if p > 0.0 then ~p * #logPdf c x else 0.0 end)
    in
      check (named (name ^ " pdf integrates to 1")) (near tol (1.0, int (#pdf c)));
      check (named (name ^ " mean")) (near (tol * (1.0 + Real.abs m)) (m, #mean c));
      check (named (name ^ " variance")) (close tol (v, #variance c));
      check (named (name ^ " skewness"))
            (near (10.0 * tol) (cm 3 / (v * Math.sqrt v), #skewness c));
      check (named (name ^ " kurtosis"))
            (near (100.0 * tol) (cm 4 / (v * v) - 3.0, #kurtosis c));
      check (named (name ^ " entropy")) (near tol (h, #entropy c))
    end

  (* n draws: mean and variance within 4 standard errors when those moments
     exist, and a chi-square test over ten cells of equal probability under
     the distribution's own cdf *)
  fun contSampler name n (c : cont) =
    let
      val (xs, _) = #sampleN c n seed0
      val rn = real n
      val m = List.foldl (op +) 0.0 xs / rn
      val v = List.foldl (fn (x, a) => a + (x - m) * (x - m)) 0.0 xs / rn
      val counts = Array.array (10, 0)
      val () =
        List.app
          (fn x =>
             let val i = Int.min (9, Int.max (0, Real.floor (10.0 * #cdf c x)))
             in Array.update (counts, i, Array.sub (counts, i) + 1) end) xs
      val e = rn / 10.0
      val chi = Array.foldl (fn (c, a) => a + (real c - e) * (real c - e) / e)
                            0.0 counts
      val (lo, hi) = #support c
    in
      check (named (name ^ " draws lie in the support"))
            (List.all (fn x => x >= lo andalso x <= hi) xs);
      if Real.isFinite (#variance c) then
        check (named (name ^ " sample mean"))
              (near (4.0 * Math.sqrt (#variance c / rn)) (#mean c, m))
      else ();
      if Real.isFinite (#kurtosis c) then
        check (named (name ^ " sample variance"))
              (near (4.0 * #variance c * Math.sqrt ((#kurtosis c + 2.0) / rn))
                    (#variance c, v))
      else ();
      check (named (name ^ " chi-square against cdf")) (chi < chiCrit 9)
    end

  (* ---------------- generic checks: discrete ---------------- *)

  type disc = { pdf : int -> real, logPdf : int -> real, cdf : int -> real,
                sf : int -> real, quantile : real -> int,
                sample : D.rng -> int * D.rng,
                sampleN : int -> D.rng -> int list * D.rng,
                mean : real, variance : real, skewness : real,
                kurtosis : real, entropy : real, mode : int,
                support : int * int option }

  (* (a, b) is a window holding all but a negligible part of the mass *)
  fun discShape name tol (c : disc) (a, b) =
    let
      val ks = upto (a, b)
      val pdfs = Vector.fromList (List.map (#pdf c) ks)
      fun p k = Vector.sub (pdfs, k - a)
      (* running sums of the pmf *)
      val cums =
        Vector.fromList
          (List.rev (#2 (List.foldl (fn (k, (acc, l)) => (acc + p k, (acc + p k) :: l))
                                    (0.0, []) ks)))
      fun cum k = Vector.sub (cums, k - a)
      val tot = cum b
      (* the definition, by brute force over the library's own cdf *)
      fun brute q =
        let fun go k = if k >= b orelse #cdf c k >= q then k else go (k + 1)
        in go a end
      val qs = [ 1E~9, 1E~3, 0.05, 0.25, 0.5, 0.75, 0.95, 0.999 ]
      val m = sumInts (fn k => real k * p k) (a, b)
      fun cm j = sumInts (fn k => Math.pow (real k - m, real j) * p k) (a, b)
      val v = cm 2
      val h = sumInts (fn k => if p k > 0.0 then ~(p k) * #logPdf c k else 0.0) (a, b)
      val (lo, hiOpt) = #support c
      val best = List.foldl (fn (k, x) => Real.max (x, p k)) 0.0 ks
    in
      check (named (name ^ " pmf sums to 1")) (near tol (1.0, tot));
      check (named (name ^ " cdf is the running sum of the pmf"))
            (List.all (fn k => near tol (cum k, #cdf c k)) ks);
      check (named (name ^ " sf is the remaining sum"))
            (List.all (fn k => near tol (tot - cum k, #sf c k)) ks);
      check (named (name ^ " cdf non-decreasing, in [0,1]"))
            (List.all (fn k => #cdf c k >= #cdf c (k - 1) * (1.0 - 1E~14) andalso
                               #cdf c k >= 0.0 andalso #cdf c k <= 1.0) ks);
      check (named (name ^ " exp logPdf = pdf"))
            (List.all (fn k => expOf (#logPdf c k) (p k)) ks);
      check (named (name ^ " quantile is the smallest k with cdf k >= q"))
            (List.all (fn q => #quantile c q = brute q) qs);
      check (named (name ^ " quantile (cdf k) = k"))
            (List.all (fn k => not (p k > 1E~12 andalso #cdf c k < 1.0 - 1E~9)
                               orelse #quantile c (#cdf c k) = k) ks);
      check (named (name ^ " quantile 0 is the lower end of the support"))
            (#quantile c 0.0 = lo);
      check (named (name ^ " quantile 1"))
            (case hiOpt of
                 SOME hi => #quantile c 1.0 = hi
               | NONE => isDomain (fn () => ignore (#quantile c 1.0)));
      check (named (name ^ " quantile refuses q outside [0,1]"))
            (List.all (fn q => isDomain (fn () => ignore (#quantile c q)))
                      [~1E~9, 1.000001, nan, inf]);
      check (named (name ^ " support"))
            (p lo > 0.0 andalso Real.== (#pdf c (lo - 1), 0.0) andalso
             (case hiOpt of
                  (* the mass at hi may underflow; its log does not *)
                  SOME hi => #logPdf c hi > ~1E300 andalso
                             Real.== (#pdf c (hi + 1), 0.0)
                | NONE => true));
      check (named (name ^ " mean")) (near (tol * (1.0 + Real.abs m)) (m, #mean c));
      check (named (name ^ " variance")) (close (10.0 * tol) (v, #variance c));
      check (named (name ^ " skewness"))
            (near (100.0 * tol) (cm 3 / (v * Math.sqrt v), #skewness c));
      check (named (name ^ " kurtosis"))
            (near (1000.0 * tol) (cm 4 / (v * v) - 3.0, #kurtosis c));
      check (named (name ^ " entropy")) (near (10.0 * tol) (h, #entropy c));
      check (named (name ^ " mode has the largest pmf"))
            (p (#mode c) >= best * (1.0 - 1E~12));
      check (named (name ^ " extreme k"))
            (Real.== (#pdf c (!minIntRef), 0.0) andalso
             Real.== (#cdf c (!minIntRef), 0.0) andalso
             Real.== (#sf c (!minIntRef), 1.0) andalso
             #logPdf c (!minIntRef) < ~1E300 andalso
             Real.== (#pdf c (!maxIntRef), 0.0) andalso
             Real.== (#cdf c (!maxIntRef), 1.0) andalso
             Real.== (#sf c (!maxIntRef), 0.0) andalso
             #logPdf c (!maxIntRef) < ~700.0)
    end

  (* Chi-square of observed counts against expected ones over cells a .. b,
     pooling neighbours from the left until each pool expects at least 5; what
     is left over at the end joins the last pool. Returns (statistic, pools). *)
  fun pooledChi (observed : int -> int, expected : int -> real) (a, b) =
    let
      fun term (ob, e) = if e > 0.0 then (ob - e) * (ob - e) / e else 0.0
      (* (pOb, pE) is the last complete pool, not yet counted *)
      fun go (k, ob, e, pOb, pE, chi, cells) =
        if k > b then (chi + term (pOb + ob, pE + e), cells)
        else
          let val ob' = ob + real (observed k)
              val e' = e + expected k
          in
            if e' >= 5.0
            then go (k + 1, 0.0, 0.0, ob', e', chi + term (pOb, pE), cells + 1)
            else go (k + 1, ob', e', pOb, pE, chi, cells)
          end
    in go (a, 0.0, 0.0, 0.0, 0.0, 0.0, 0) end

  fun discSamplerWith name (draws : int list) (c : disc) (a, b) =
    let
      val n = length draws
      val rn = real n
      val xs = List.map real draws
      val m = List.foldl (op +) 0.0 xs / rn
      val v = List.foldl (fn (x, acc) => acc + (x - m) * (x - m)) 0.0 xs / rn
      val counts = Array.array (b - a + 1, 0)
      val () =
        List.app
          (fn k =>
             let val i = Int.min (b, Int.max (a, k)) - a
             in Array.update (counts, i, Array.sub (counts, i) + 1) end) draws
      val (chi, cells) =
        pooledChi (fn k => Array.sub (counts, k - a), fn k => rn * #pdf c k) (a, b)
      val (lo, hiOpt) = #support c
    in
      check (named (name ^ " draws lie in the support"))
            (List.all (fn k => k >= lo andalso
                               (case hiOpt of SOME hi => k <= hi | NONE => true))
                      draws);
      check (named (name ^ " sample mean"))
            (near (4.0 * Math.sqrt (#variance c / rn) + 1E~12) (#mean c, m));
      if #variance c > 0.0 then
        check (named (name ^ " sample variance"))
              (near (4.0 * #variance c * Math.sqrt ((#kurtosis c + 2.0) / rn))
                    (#variance c, v))
      else ();
      check (named (name ^ " chi-square against pmf"))
            (cells < 2 orelse chi < chiCrit (cells - 1))
    end
  fun discSampler name n (c : disc) window =
    discSamplerWith name (#1 (#sampleN c n seed0)) c window

  (* sampleN is n calls of sample, and leaves the same state behind *)
  fun sameStream name (eq : 'a * 'a -> bool) (sample : D.rng -> 'a * D.rng)
                      (sampleN : int -> D.rng -> 'a list * D.rng) =
    let
      fun iter (0, acc, s) = (List.rev acc, s)
        | iter (i, acc, s) = let val (x, s') = sample s in iter (i - 1, x :: acc, s') end
      val (xs, s1) = iter (40, [], seed0)
      val (ys, s2) = sampleN 40 seed0
      val (zs, s3) = sampleN 0 seed0
    in
      check (named (name ^ " sampleN = repeated sample"))
            (length ys = 40 andalso ListPair.all eq (xs, ys)
             andalso #1 (R.next s1) = #1 (R.next s2));
      check (named (name ^ " sampleN 0 draws nothing"))
            (null zs andalso #1 (R.next s3) = #1 (R.next seed0));
      check (named (name ^ " sampleN ~1 raises Domain"))
            (isDomain (fn () => ignore (sampleN ~1 seed0)))
    end

  (* ---------------- the distributions under test ---------------- *)

  val conts : (string * cont) list =
    [ ("Normal(1.5,2)", CNormal.pack { mu = 1.5, sigma = 2.0 }),
      ("Gamma(3.5,2)", CGamma.pack { shape = 3.5, scale = 2.0 }),
      ("Gamma(0.5,3)", CGamma.pack { shape = 0.5, scale = 3.0 }),
      ("Gamma(40,0.1)", CGamma.pack { shape = 40.0, scale = 0.1 }),
      ("Beta(2,3)", CBeta.pack { alpha = 2.0, beta = 3.0 }),
      ("Beta(0.5,0.25)", CBeta.pack { alpha = 0.5, beta = 0.25 }),
      ("Beta(30,8)", CBeta.pack { alpha = 30.0, beta = 8.0 }),
      ("Uniform(-2,3)", CUniform.pack { lo = ~2.0, hi = 3.0 }),
      ("Exponential(2.5)", CExponential.pack { rate = 2.5 }),
      ("LogNormal(0.5,0.5)", CLogNormal.pack { mu = 0.5, sigma = 0.5 }),
      ("ChiSquare(7)", CChiSquare.pack { df = 7.0 }),
      ("ChiSquare(0.8)", CChiSquare.pack { df = 0.8 }),
      ("StudentT(30)", CStudentT.pack { df = 30.0 }),
      ("StudentT(8)", CStudentT.pack { df = 8.0 }),
      ("StudentT(0.5)", CStudentT.pack { df = 0.5 }),
      ("FDist(6,60)", CFDist.pack { d1 = 6.0, d2 = 60.0 }),
      ("FDist(1.5,3)", CFDist.pack { d1 = 1.5, d2 = 3.0 }) ]

  (* smooth enough, with light enough tails, for Simpson's rule *)
  val integrable =
    [ "Normal(1.5,2)", "Gamma(3.5,2)", "Gamma(40,0.1)", "Beta(2,3)",
      "Beta(30,8)", "Uniform(-2,3)", "Exponential(2.5)", "LogNormal(0.5,0.5)",
      "ChiSquare(7)", "StudentT(30)", "FDist(6,60)" ]

  val weights = Vector.fromList [0.5, 2.0, 0.0, 1.0, 1.5, 0.25]

  (* name, distribution, a window holding all but a negligible part of the
     mass, and how many draws the sampler check takes (fewer where one draw
     spends hundreds of uniforms) *)
  val discs : (string * disc * (int * int) * int) list =
    [ ("Poisson(3.5)", KPoisson.pack { lambda = 3.5 }, (0, 70), 20000),
      ("Poisson(120.5)", KPoisson.pack { lambda = 120.5 }, (0, 400), 4000),
      ("Binomial(20,0.3)", KBinomial.pack { n = 20, p = 0.3 }, (0, 20), 20000),
      ("Binomial(300,0.02)", KBinomial.pack { n = 300, p = 0.02 }, (0, 300), 2000),
      ("Bernoulli(0.3)", KBernoulli.pack { p = 0.3 }, (0, 1), 20000),
      ("Geometric(0.125)", KGeometric.pack { p = 0.125 }, (0, 400), 20000),
      ("NegBinomial(2.5,0.2)", KNegBinomial.pack { r = 2.5, p = 0.2 }, (0, 700), 20000),
      ("NegBinomial(0.4,0.6)", KNegBinomial.pack { r = 0.4, p = 0.6 }, (0, 100), 20000),
      ("Hypergeometric(60,25,18)",
       KHypergeometric.pack { total = 60, successes = 25, draws = 18 }, (0, 18), 20000),
      ("Hypergeometric(30,22,20)",
       KHypergeometric.pack { total = 30, successes = 22, draws = 20 }, (12, 20), 20000),
      ("DiscreteUniform(-3,8)", KDiscreteUniform.pack { lo = ~3, hi = 8 }, (~3, 8), 20000),
      ("Categorical", KCategorical.pack weights, (0, 5), 20000) ]

  fun realEq (a : real, b) = Real.== (a, b)
  fun intEq (a : int, b) = a = b

  fun shapes () =
    ( section (named "continuous: quantile, cdf, sf, logPdf agree")
    ; List.app (fn (name, c) => contShape name 1E~9 c) conts
    ; section (named "continuous: moments against integrals of the pdf")
    ; List.app (fn (name, c) =>
                  if List.exists (fn n => n = name) integrable
                  then contMoments name 1E~7 c else ()) conts
    ; section (named "discrete: pmf, cdf, sf, quantile, moments by summation")
    ; List.app (fn (name, c, w, _) => discShape name 1E~11 c w) discs )

  fun samplers () =
    ( section (named "continuous samplers")
    ; List.app (fn (name, c) => contSampler name 20000 c) conts
    ; List.app (fn (name, c) => sameStream name realEq (#sample c) (#sampleN c)) conts
    ; section (named "discrete samplers")
    ; List.app (fn (name, c, w, n) => discSampler name n c w) discs
    ; List.app (fn (name, c, _, _) => sameStream name intEq (#sample c) (#sampleN c)) discs
    ; discSampler "Poisson(700)" 20000 (KPoisson.pack { lambda = 700.0 }) (500, 900)
    ; discSampler "Hypergeometric(5000,1200,900)" 500
        (KHypergeometric.pack { total = 5000, successes = 1200, draws = 900 })
        (130, 310)
    ; section (named "Binomial.sampleFast")
    ; List.app
        (fn (name, par : D.Binomial.param, window) =>
           ( discSamplerWith ("sampleFast " ^ name)
               (#1 (D.Binomial.sampleFastN par 20000 seed0))
               (KBinomial.pack par) window
           ; sameStream ("sampleFast " ^ name) intEq
               (D.Binomial.sampleFast par) (D.Binomial.sampleFastN par) ))
        [ ("(10,0.3) inversion", { n = 10, p = 0.3 }, (0, 10)),
          ("(40,0.9) inversion, flipped", { n = 40, p = 0.9 }, (0, 40)),
          ("(1000000,3e-6) inversion", { n = 1000000, p = 3E~6 }, (0, 40)),
          ("(1000,0.3) BTRS", { n = 1000, p = 0.3 }, (200, 400)),
          ("(1000,0.97) BTRS, flipped", { n = 1000, p = 0.97 }, (930, 1000)),
          ("(25,0.5) BTRS", { n = 25, p = 0.5 }, (0, 25)),
          ("(1000000,0.5) BTRS", { n = 1000000, p = 0.5 }, (496500, 503500)) ]
    ; if tag = "" then
        (* Regression pins for the SplitMix64 stream: the sum of the draws the
           chi-square checks above accepted. A change to a constant of the
           rejection sampler too small for those checks to see still moves
           these sums. *)
        List.app
          (fn (name, par : D.Binomial.param, n, sum) =>
             checkInt ("sampleFast " ^ name ^ " stream is unchanged")
               (sum, List.foldl (op +) 0 (#1 (D.Binomial.sampleFastN par n seed0))))
          [ ("(10,0.3)", { n = 10, p = 0.3 }, 20000, 59949),
            ("(1000,0.3)", { n = 1000, p = 0.3 }, 20000, 6000894),
            ("(1000,0.97)", { n = 1000, p = 0.97 }, 20000, 19399962),
            ("(1000000,0.5)", { n = 1000000, p = 0.5 }, 2000, 999995760) ]
      else ()
    ; check (named "sampleFast with p = 0 and p = 1")
        (#1 (D.Binomial.sampleFast { n = 50, p = 0.0 } seed0) = 0 andalso
         #1 (D.Binomial.sampleFast { n = 50, p = 1.0 } seed0) = 50 andalso
         #1 (D.Binomial.sampleFast { n = 0, p = 0.4 } seed0) = 0)
    ; section (named "Categorical alias table")
    ; let
        val t = D.Categorical.prepare weights
        val (a, s1) = D.Categorical.sampleWithN t 25 seed0
        val (b, s2) = D.Categorical.sampleN weights 25 seed0
        fun iter (0, acc, s) = List.rev acc
          | iter (i, acc, s) =
              let val (k, s') = D.Categorical.sampleWith t s
              in iter (i - 1, k :: acc, s') end
      in
        check (named "sampleWithN, sampleN and sampleWith give one stream")
              (a = b andalso a = iter (25, [], seed0)
               andalso #1 (R.next s1) = #1 (R.next s2));
        check (named "a zero weight is never drawn")
              (List.all (fn k => k <> 2)
                        (#1 (D.Categorical.sampleWithN t 20000 seed0)));
        check (named "one weight: always index 0")
              (List.all (fn k => k = 0)
                 (#1 (D.Categorical.sampleN (Vector.fromList [3.0]) 50 seed0)))
      end )

  (* ---------------- particular values ---------------- *)

  fun particulars () =
  let
    val () = section (named "logPdf and sf where pdf and 1 - cdf give nothing")
    val std : D.Normal.param = { mu = 0.0, sigma = 1.0 }
    val lnSqrt2Pi = 0.5 * Math.ln (2.0 * Math.pi)
    val () = check (named "Normal pdf 50 underflows, logPdf does not")
               (Real.== (D.Normal.pdf std 50.0, 0.0) andalso
                close 1E~15 (~1250.0 - lnSqrt2Pi, D.Normal.logPdf std 50.0))
    val () = check (named "1 - Normal cdf 10 is 0, sf 10 is not")
               (Real.== (1.0 - D.Normal.cdf std 10.0, 0.0) andalso
                close 1E~11 (7.6198530241605261E~24, D.Normal.sf std 10.0))
    val g2 : D.Gamma.param = { shape = 2.0, scale = 1.0 }
    (* Q(2, x) = (1 + x) e^-x *)
    val () = check (named "1 - Gamma(2,1) cdf 45 is 0, sf 45 is not")
               (Real.== (1.0 - D.Gamma.cdf g2 45.0, 0.0) andalso
                close 1E~12 (46.0 * Math.exp (~45.0), D.Gamma.sf g2 45.0))
    (* ln k! as a plain sum, independent of the library's log-gamma *)
    val lnFact1000 = sumInts (fn k => Math.ln (real k)) (1, 1000)
    val () = check (named "Poisson(1) logPdf 1000")
               (Real.== (D.Poisson.pdf { lambda = 1.0 } 1000, 0.0) andalso
                close 1E~13 (~1.0 - lnFact1000,
                             D.Poisson.logPdf { lambda = 1.0 } 1000))
    val () = check (named "Binomial(1000,1e-3) logPdf 1000 = 1000 ln p")
               (close 1E~12 (1000.0 * Math.ln 1E~3,
                             D.Binomial.logPdf { n = 1000, p = 1E~3 } 1000))
    val () = check (named "logPdf is ~inf off the support")
               (List.all (fn l => l < ~1E300)
                  [ D.Gamma.logPdf g2 ~1.0, D.Gamma.logPdf g2 0.0,
                    D.Beta.logPdf { alpha = 2.0, beta = 2.0 } 1.5,
                    D.Uniform.logPdf { lo = 0.0, hi = 1.0 } 2.0,
                    D.Exponential.logPdf { rate = 1.0 } ~0.5,
                    D.LogNormal.logPdf { mu = 0.0, sigma = 1.0 } 0.0,
                    D.FDist.logPdf { d1 = 3.0, d2 = 4.0 } ~2.0,
                    D.Poisson.logPdf { lambda = 0.0 } 3,
                    D.Binomial.logPdf { n = 5, p = 0.0 } 1,
                    D.Binomial.logPdf { n = 5, p = 1.0 } 4,
                    D.Bernoulli.logPdf { p = 1.0 } 0,
                    D.Geometric.logPdf { p = 1.0 } 2,
                    D.Categorical.logPdf weights 2 ])
    val () = check (named "logPdf is 0 at a certain outcome")
               (List.all (fn l => Real.== (l, 0.0))
                  [ D.Poisson.logPdf { lambda = 0.0 } 0,
                    D.Binomial.logPdf { n = 5, p = 0.0 } 0,
                    D.Binomial.logPdf { n = 5, p = 1.0 } 5,
                    D.Geometric.logPdf { p = 1.0 } 0,
                    D.NegBinomial.logPdf { r = 2.0, p = 1.0 } 0,
                    D.Hypergeometric.logPdf { total = 7, successes = 7, draws = 3 } 3 ])

    val () = section (named "entropy against quadrature and summation")
    val () = List.app (fn (name, e, a) => check (named ("entropy " ^ name)) (near 1E~11 (e, a)))
      [ ("Normal(0,1)", 0.5 + lnSqrt2Pi, D.Normal.entropy std),
        ("Gamma(3.5,2)", 2.6362291812939116, D.Gamma.entropy { shape = 3.5, scale = 2.0 }),
        ("Gamma(0.5,3)", 1.1892222185820980, D.Gamma.entropy { shape = 0.5, scale = 3.0 }),
        ("Beta(2,3)", ~2.3490664978800031E~1, D.Beta.entropy { alpha = 2.0, beta = 3.0 }),
        ("StudentT(5)", 1.6275026724143960, D.StudentT.entropy { df = 5.0 }),
        ("FDist(5,12)", 1.0815894027424703, D.FDist.entropy { d1 = 5.0, d2 = 12.0 }),
        ("Poisson(3.5)", 2.0151725225129723, D.Poisson.entropy { lambda = 3.5 }),
        ("Poisson(1500), series", 5.0754931526600893, D.Poisson.entropy { lambda = 1500.0 }),
        ("Binomial(20,0.3)", 2.1325386416614899, D.Binomial.entropy { n = 20, p = 0.3 }),
        ("NegBinomial(2.5,0.2)", 3.2214741282217234, D.NegBinomial.entropy { r = 2.5, p = 0.2 }),
        ("Bernoulli(0.5)", Math.ln 2.0, D.Bernoulli.entropy { p = 0.5 }),
        ("Bernoulli(0)", 0.0, D.Bernoulli.entropy { p = 0.0 }),
        ("DiscreteUniform(1,8)", Math.ln 8.0, D.DiscreteUniform.entropy { lo = 1, hi = 8 }),
        ("Categorical, equal weights", Math.ln 4.0,
         D.Categorical.entropy (Vector.fromList [2.0, 2.0, 2.0, 2.0])) ]
    (* the sum and the series meet where Poisson.entropy changes method *)
    val () = check (named "Poisson entropy continuous at lambda = 1000")
               (near 1E~6 (D.Poisson.entropy { lambda = 1000.0 },
                           D.Poisson.entropy { lambda = 1000.001 }))
    val () = check (named "Binomial(1e7,0.5) entropy near the normal limit")
               (near 1E~6 (0.5 * Math.ln (2.0 * Math.pi * Math.exp 1.0 * 2.5E6),
                           D.Binomial.entropy { n = 10000000, p = 0.5 }))
    (* where the quadrature hands over to the normal expansion, var = 1e8:
       entropies at variances v and v (1 + 2e-6) differ by 1e-6 *)
    val () = check (named "entropy continuous where the method changes at variance 1e8")
               (near 1E~12
                  (1E~6, D.NegBinomial.entropy { r = 200000200.0, p = 0.5 }
                         - D.NegBinomial.entropy { r = 199999800.0, p = 0.5 }) andalso
                near 1E~12
                  (1E~6, D.Binomial.entropy { n = 400000400, p = 0.5 }
                         - D.Binomial.entropy { n = 399999600, p = 0.5 }))

    val () = section (named "modes")
    fun bmode (a, b) = D.Beta.mode { alpha = a, beta = b }
    val () = check (named "Beta modes")
               (near 1E~15 (0.25, bmode (2.0, 4.0)) andalso
                Real.== (bmode (1.0, 1.0), 0.5) andalso
                Real.== (bmode (0.5, 3.0), 0.0) andalso
                Real.== (bmode (1.0, 2.0), 0.0) andalso
                Real.== (bmode (3.0, 0.5), 1.0) andalso
                Real.== (bmode (2.0, 1.0), 1.0) andalso
                Real.isNan (bmode (0.5, 0.5)))
    val () = check (named "continuous modes maximise the pdf")
               (List.all
                  (fn (name, c : cont) =>
                     let val m = #mode c
                         val p = #pdf c m
                     in Real.isNan m orelse
                        (* J-shaped densities peak at an end, where pdf is 0
                           by convention *)
                        Real.== (m, #1 (#support c)) orelse
                        Real.== (m, #2 (#support c)) orelse
                        (p >= #pdf c (m * (1.0 + 1E~4) + 1E~4) andalso
                         p >= #pdf c (m * (1.0 - 1E~4) - 1E~4))
                     end) conts)
    val () = check (named "integer modes")
               (D.Poisson.mode { lambda = 3.5 } = 3 andalso
                D.Poisson.mode { lambda = 0.0 } = 0 andalso
                D.Binomial.mode { n = 20, p = 0.3 } = 6 andalso
                (* floor ((n + 1) p) = 1, where floor (n p) would be 0 *)
                D.Binomial.mode { n = 5, p = 0.19 } = 1 andalso
                D.Binomial.mode { n = 20, p = 1.0 } = 20 andalso
                D.Binomial.mode { n = 0, p = 0.5 } = 0 andalso
                D.Bernoulli.mode { p = 0.7 } = 1 andalso
                D.Geometric.mode { p = 0.2 } = 0 andalso
                D.NegBinomial.mode { r = 0.5, p = 0.2 } = 0 andalso
                D.Categorical.mode weights = 1 andalso
                (* the first of equal largest weights *)
                D.Categorical.mode (Vector.fromList [1.0, 3.0, 3.0]) = 1)

    val () = section (named "moments that are infinite or do not exist")
    fun tvar df = D.StudentT.variance { df = df }
    val () = check (named "StudentT moments by df")
               (Real.isNan (D.StudentT.mean { df = 1.0 }) andalso
                Real.== (D.StudentT.mean { df = 1.5 }, 0.0) andalso
                Real.isNan (tvar 1.0) andalso Real.== (tvar 2.0, inf) andalso
                near 1E~15 (3.0, tvar 3.0) andalso
                Real.isNan (D.StudentT.skewness { df = 3.0 }) andalso
                Real.== (D.StudentT.kurtosis { df = 4.0 }, inf) andalso
                Real.isNan (D.StudentT.kurtosis { df = 2.0 }) andalso
                near 1E~15 (1.0, D.StudentT.kurtosis { df = 10.0 }))
    val () = check (named "FDist moments by d2")
               (Real.== (D.FDist.mean { d1 = 3.0, d2 = 2.0 }, inf) andalso
                near 1E~15 (2.0, D.FDist.mean { d1 = 3.0, d2 = 4.0 }) andalso
                Real.== (D.FDist.variance { d1 = 3.0, d2 = 4.0 }, inf) andalso
                Real.isNan (D.FDist.variance { d1 = 3.0, d2 = 2.0 }) andalso
                (* with a finite variance (d2 > 4) a divergent third or fourth
                   moment makes these infinite; without one they do not exist *)
                Real.== (D.FDist.skewness { d1 = 5.0, d2 = 5.0 }, inf) andalso
                Real.== (D.FDist.skewness { d1 = 3.0, d2 = 6.0 }, inf) andalso
                Real.isFinite (D.FDist.skewness { d1 = 3.0, d2 = 6.5 }) andalso
                Real.isNan (D.FDist.skewness { d1 = 3.0, d2 = 4.0 }) andalso
                Real.== (D.FDist.kurtosis { d1 = 5.0, d2 = 7.0 }, inf) andalso
                Real.== (D.FDist.kurtosis { d1 = 3.0, d2 = 8.0 }, inf) andalso
                Real.isFinite (D.FDist.kurtosis { d1 = 3.0, d2 = 8.5 }) andalso
                Real.isNan (D.FDist.kurtosis { d1 = 3.0, d2 = 4.0 }))
    val () = check (named "zero variance: skewness and kurtosis are NaN")
               (List.all Real.isNan
                  [ D.Poisson.skewness { lambda = 0.0 }, D.Poisson.kurtosis { lambda = 0.0 },
                    D.Binomial.skewness { n = 9, p = 0.0 }, D.Binomial.kurtosis { n = 0, p = 0.5 },
                    D.Bernoulli.skewness { p = 1.0 }, D.Bernoulli.kurtosis { p = 0.0 },
                    D.Geometric.skewness { p = 1.0 }, D.Geometric.kurtosis { p = 1.0 },
                    D.NegBinomial.skewness { r = 2.0, p = 1.0 },
                    D.NegBinomial.kurtosis { r = 2.0, p = 1.0 },
                    D.Hypergeometric.skewness { total = 9, successes = 0, draws = 4 },
                    D.Hypergeometric.kurtosis { total = 9, successes = 9, draws = 4 },
                    D.DiscreteUniform.skewness { lo = 4, hi = 4 },
                    D.DiscreteUniform.kurtosis { lo = 4, hi = 4 },
                    D.Categorical.skewness (Vector.fromList [0.0, 1.0]),
                    D.Categorical.kurtosis (Vector.fromList [0.0, 1.0]) ])

    val () = section (named "degenerate and boundary parameters")
    val () = check (named "Poisson(0) is a point mass at 0")
               (D.Poisson.quantile { lambda = 0.0 } 1.0 = 0 andalso
                Real.== (D.Poisson.sf { lambda = 0.0 } 0, 0.0) andalso
                Real.== (D.Poisson.entropy { lambda = 0.0 }, 0.0))
    val () = check (named "Binomial with p = 0, p = 1, n = 0")
               (D.Binomial.quantile { n = 9, p = 0.0 } 0.7 = 0 andalso
                D.Binomial.quantile { n = 9, p = 1.0 } 0.7 = 9 andalso
                D.Binomial.quantile { n = 0, p = 0.3 } 0.7 = 0 andalso
                Real.== (D.Binomial.sf { n = 9, p = 1.0 } 8, 1.0) andalso
                Real.== (D.Binomial.sf { n = 9, p = 0.0 } 0, 0.0) andalso
                Real.== (D.Binomial.entropy { n = 9, p = 1.0 }, 0.0))
    val () = check (named "Geometric(1) and NegBinomial(r,1) are point masses at 0")
               (D.Geometric.quantile { p = 1.0 } 1.0 = 0 andalso
                Real.== (D.Geometric.cdf { p = 1.0 } 0, 1.0) andalso
                #1 (D.Geometric.sample { p = 1.0 } seed0) = 0 andalso
                D.NegBinomial.quantile { r = 3.0, p = 1.0 } 1.0 = 0 andalso
                Real.== (D.NegBinomial.sf { r = 3.0, p = 1.0 } 0, 0.0) andalso
                #1 (D.NegBinomial.sample { r = 3.0, p = 1.0 } seed0) = 0)
    val () = check (named "Hypergeometric with nothing to choose")
               (let val p = { total = 0, successes = 0, draws = 0 }
                in Real.== (D.Hypergeometric.pdf p 0, 1.0) andalso
                   Real.== (D.Hypergeometric.mean p, 0.0) andalso
                   D.Hypergeometric.quantile p 0.5 = 0 andalso
                   #1 (D.Hypergeometric.sample p seed0) = 0 andalso
                   D.Hypergeometric.support { total = 10, successes = 8, draws = 7 }
                     = (5, SOME 7)
                end)
    (* the whole 32-bit range, whose size does not fit a 32-bit int *)
    val () = check (named "DiscreteUniform over [-2^31, 2^31 - 1]")
               (let val lo = ~1073741824 * 2
                    val hi = 1073741823 * 2 + 1
                    val p = { lo = lo, hi = hi }
                    val (k, _) = D.DiscreteUniform.sample p seed0
                in near 1E~15 (~0.5, D.DiscreteUniform.mean p) andalso
                   near 1E~15 (0.5, D.DiscreteUniform.cdf p ~1) andalso
                   near 1E~15 (0.5, D.DiscreteUniform.sf p ~1) andalso
                   D.DiscreteUniform.quantile p 0.5 = ~1 andalso
                   D.DiscreteUniform.quantile p 1.0 = hi andalso
                   D.DiscreteUniform.quantile p 0.0 = lo andalso
                   D.DiscreteUniform.quantile p 1E~300 = lo andalso
                   D.DiscreteUniform.quantile p (1.0 - 1E~16) = hi andalso
                   near 1E~9 (32.0 * Math.ln 2.0, D.DiscreteUniform.entropy p) andalso
                   k >= lo andalso k <= hi
                end)
    val () = check (named "Exponential: closed support, pdf 0 = rate")
               (Real.== (D.Exponential.pdf { rate = 2.5 } 0.0, 2.5) andalso
                Real.== (D.Exponential.pdf { rate = 2.5 } ~1E~300, 0.0) andalso
                Real.== (D.Exponential.quantile { rate = 2.5 } 0.0, 0.0))
    val () = check (named "pdf is 0 at the ends of the Gamma family's support")
               (Real.== (D.ChiSquare.pdf { df = 2.0 } 0.0, 0.0) andalso
                Real.== (D.FDist.pdf { d1 = 2.0, d2 = 5.0 } 0.0, 0.0) andalso
                Real.== (D.LogNormal.pdf { mu = 0.0, sigma = 1.0 } 0.0, 0.0) andalso
                Real.== (D.FDist.pdf { d1 = 2.0, d2 = 5.0 } inf, 0.0) andalso
                Real.== (D.LogNormal.pdf { mu = 0.0, sigma = 1.0 } inf, 0.0))

    val () = section (named "quantiles at extreme parameters")
    fun tripTol tol name (cdf : real -> real) x q =
      check (named name) (Real.isFinite x andalso close tol (q, cdf x))
    val trip = tripTol 1E~9
    (* at shape 1e6 the cdf itself is only good to about 1e-9 (the existing
       kernel subtracts log-gammas near 1.4e7), and the quantile inherits it *)
    val () =
      let val p : D.Gamma.param = { shape = 1E6, scale = 2.0 }
      in tripTol 1E~7 "Gamma(1e6,2) quantile 0.3" (D.Gamma.cdf p) (D.Gamma.quantile p 0.3) 0.3;
         check (named "Gamma(1e6,2) quantile 0.3 near the Wilson-Hilferty value")
               (close 1E~8 (2.0 * 1E6 * Math.pow (1.0 - 1.0 / 9E6 - 0.5244005127080407 / 3E3, 3.0),
                            D.Gamma.quantile p 0.3))
      end
    val () =
      let val p : D.Gamma.param = { shape = 1E~3, scale = 1.0 }
      in trip "Gamma(1e-3,1) quantile 0.5" (D.Gamma.cdf p) (D.Gamma.quantile p 0.5) 0.5;
         trip "Gamma(1e-3,1) quantile 0.999" (D.Gamma.cdf p) (D.Gamma.quantile p 0.999) 0.999;
         (* the true value is near 1e-2000 *)
         check (named "Gamma(1e-3,1) quantile 0.01 underflows towards 0")
               (let val x = D.Gamma.quantile p 0.01 in x >= 0.0 andalso x < 1E~300 end)
      end
    val () =
      let val p : D.Beta.param = { alpha = 2E4, beta = 5E4 }
      in trip "Beta(2e4,5e4) quantile 0.9" (D.Beta.cdf p) (D.Beta.quantile p 0.9) 0.9 end
    val () =
      let val p : D.Beta.param = { alpha = 0.01, beta = 0.02 }
      in trip "Beta(0.01,0.02) quantile 0.3" (D.Beta.cdf p) (D.Beta.quantile p 0.3) 0.3;
         check (named "Beta(0.01,0.02) quantiles stay in [0,1]")
               (List.all (fn q => let val x = D.Beta.quantile p q
                                  in x >= 0.0 andalso x <= 1.0 end) qGrid)
      end
    val () =
      let val p : D.StudentT.param = { df = 1.0 }
      (* Cauchy: quantile q = tan (pi (q - 1/2)) *)
      in check (named "StudentT(1) quantiles are Cauchy's")
               (List.all (fn q => close 1E~9 (Math.tan (Math.pi * (q - 0.5)),
                                              D.StudentT.quantile p q))
                         [1E~6, 0.01, 0.2, 0.7, 0.95, 0.99999]);
         check (named "StudentT(1) quantile 1e-200")
               (close 1E~9 (~1E200 / Math.pi, D.StudentT.quantile p 1E~200))
      end
    val () =
      let val p : D.Poisson.param = { lambda = 1E9 }
          val k = D.Poisson.quantile p 0.999
      in check (named "Poisson(1e9) quantile 0.999")
               (D.Poisson.cdf p k >= 0.999 andalso D.Poisson.cdf p (k - 1) < 0.999
                andalso Real.abs (real k - 1E9 - 3.0902 * 31622.8) < 40.0)
      end
    val () =
      let val p : D.Binomial.param = { n = 2000000000, p = 0.25 }
          val k = D.Binomial.quantile p 0.01
      in check (named "Binomial(2e9,0.25) quantile 0.01")
               (D.Binomial.cdf p k >= 0.01 andalso D.Binomial.cdf p (k - 1) < 0.01
                andalso Real.abs (real k - 5E8 + 2.3263 * 19364.9) < 40.0)
      end
    val () =
      let val p : D.NegBinomial.param = { r = 50.0, p = 1E~4 }
          val k = D.NegBinomial.quantile p 0.5
      in check (named "NegBinomial(50,1e-4) median")
               (D.NegBinomial.cdf p k >= 0.5 andalso D.NegBinomial.cdf p (k - 1) < 0.5)
      end
    val () = check (named "quantiles refuse shapes above 2e9")
               (List.all isDomain
                  [ fn () => ignore (D.Gamma.quantile { shape = 2.1E9, scale = 1.0 } 0.5),
                    fn () => ignore (D.Beta.quantile { alpha = 2.1E9, beta = 1.0 } 0.5),
                    fn () => ignore (D.Beta.quantile { alpha = 1.0, beta = 2.1E9 } 0.5),
                    fn () => ignore (D.ChiSquare.quantile { df = 4.2E9 } 0.5),
                    fn () => ignore (D.StudentT.quantile { df = 4.2E9 } 0.3),
                    fn () => ignore (D.FDist.quantile { d1 = 4.2E9, d2 = 3.0 } 0.5),
                    fn () => ignore (D.FDist.quantile { d1 = 3.0, d2 = 4.2E9 } 0.9),
                    fn () => ignore (D.Poisson.quantile { lambda = 2.1E9 } 0.5),
                    fn () => ignore (D.NegBinomial.quantile { r = 2.1E9, p = 0.5 } 0.5) ]
                andalso
                (* ... but not their ends, nor anything below the limit *)
                Real.== (D.Gamma.quantile { shape = 2.1E9, scale = 1.0 } 0.0, 0.0) andalso
                Real.== (D.StudentT.quantile { df = 4.2E9 } 0.5, 0.0) andalso
                Real.== (D.Beta.quantile { alpha = 2.1E9, beta = 1.0 } 1.0, 1.0))
    val () = checkDomain "Poisson(1e300) quantile does not fit"
               (fn () => ignore (D.Poisson.quantile { lambda = 1E300 } 0.5))
    val () = checkDomain "Geometric(1e-300) quantile does not fit"
               (fn () => ignore (D.Geometric.quantile { p = 1E~300 } 0.5))
    val () = checkDomain "NegBinomial(1,1e-300) quantile does not fit"
               (fn () => ignore (D.NegBinomial.quantile { r = 1.0, p = 1E~300 } 0.5))
    val () = checkDomain "Poisson(1e300) mode does not fit"
               (fn () => ignore (D.Poisson.mode { lambda = 1E300 }))
    val () = checkDomain "NegBinomial(5,1e-300) mode does not fit"
               (fn () => ignore (D.NegBinomial.mode { r = 5.0, p = 1E~300 }))
    val () = checkDomain "Geometric(1e-9) sample is refused"
               (fn () => ignore (D.Geometric.sample { p = 1E~9 } seed0))
    val () = checkDomain "NegBinomial(1e9,1e-9) sample is refused"
               (fn () => ignore (D.NegBinomial.sample { r = 1E9, p = 1E~9 } seed0))
    val () = check (named "Geometric(2e-8) sample fits an int")
               (#1 (D.Geometric.sample { p = 2E~8 } seed0) >= 0)
  in () end

  (* ---------------- hard cases ---------------- *)

  (* Parameters and arguments where a tail formed as 1 minus the other, a
     difference of log-gammas, or a product that leaves the real range once
     gave wrong values. Reference values: mpmath at 360 digits, from series of
     positive terms for the incomplete functions and by bisection for the
     quantiles; the lattice entropies by direct summation. *)
  fun hard () =
  let
    (* 1 - 2^-53 and 1 - 2^-52, exact *)
    val q53 = Real.nextAfter (1.0, 0.0)
    val q52 = Real.nextAfter (q53, 0.0)
    val tinyRows = [
      ("Beta(0.01,1) sf 1e-20", 0.36904265551980675,
       D.Beta.sf { alpha = 0.01, beta = 1.0 } 1E~20),
      ("Beta(0.01,1) quantile 0.6", 6.533186235000692E~23,
       D.Beta.quantile { alpha = 0.01, beta = 1.0 } 0.6),
      ("Beta(0.3,2) sf 1e-40", 0.9999999999987,
       D.Beta.sf { alpha = 0.3, beta = 2.0 } 1E~40),
      ("Gamma(0.1,1) quantile 1e-20", 6.073048362408034E~201,
       D.Gamma.quantile { shape = 0.1, scale = 1.0 } 1E~20),
      ("Gamma(0.1,1) quantile 1e-17", 6.0730483624080185E~171,
       D.Gamma.quantile { shape = 0.1, scale = 1.0 } 1E~17),
      ("Gamma(3,1e200) quantile 1e-300", 1.8171205928321396E100,
       D.Gamma.quantile { shape = 3.0, scale = 1E200 } 1E~300),
      ("ChiSquare(1) quantile 1e-90", 1.5707963267948965E~180,
       D.ChiSquare.quantile { df = 1.0 } 1E~90),
      ("Beta(0.5,0.5) quantile 1e-100", 2.4674011002723397E~200,
       D.Beta.quantile { alpha = 0.5, beta = 0.5 } 1E~100),
      ("FDist(1,1) quantile 1e-120", 2.4674011002723397E~240,
       D.FDist.quantile { d1 = 1.0, d2 = 1.0 } 1E~120),
      ("StudentT(0.5) quantile 1e-50", ~1.02849115631634E99,
       D.StudentT.quantile { df = 0.5 } 1E~50),
      ("FDist(289.07,0.01345) quantile 0.41626", 6.87689037828306E32,
       D.FDist.quantile { d1 = 289.07, d2 = 0.01345 } 0.41626),
      ("FDist(2,0.05) quantile 0.5", 27487790694.374958,
       D.FDist.quantile { d1 = 2.0, d2 = 0.05 } 0.5),
      ("FDist(0.05,2) quantile 0.5", 3.637978807095027E~11,
       D.FDist.quantile { d1 = 0.05, d2 = 2.0 } 0.5),
      ("StudentT(3) quantile 0.5 + 1e-9", 2.720698969404703E~9,
       D.StudentT.quantile { df = 3.0 } (0.5 + 1E~9)),
      ("Gamma(2,1) quantile 1 - 2^-53", 40.461567483087464,
       D.Gamma.quantile { shape = 2.0, scale = 1.0 } q53),
      ("FDist(3,4) quantile 1 - 2^-53", 173274340.21437675,
       D.FDist.quantile { d1 = 3.0, d2 = 4.0 } q53),
      ("FDist(1e8,0.02) quantile 1 - 8.5e-4", 2.0194558289748563E305,
       D.FDist.quantile { d1 = 1E8, d2 = 0.02 } (1.0 - 8.5E~4)),
      ("ChiSquare(2.02) cdf 1e-295", 5.547656977312583E~299,
       D.ChiSquare.cdf { df = 2.02 } 1E~295),
      ("StudentT(3) quantile 0.5 + 1e-12", 2.7206388598084885E~12,
       D.StudentT.quantile { df = 3.0 } (0.5 + 1E~12))
    ]
    val smallRows = [
      ("ChiSquare(1e-6) sf 1", 2.798868707329886E~7,
       D.ChiSquare.sf { df = 1E~6 } 1.0),
      ("Gamma(1e-12,1) sf 0.5", 5.597735947764542E~13,
       D.Gamma.sf { shape = 1E~12, scale = 1.0 } 0.5),
      ("Gamma(1e-12,1) sf 1.5", 1.0001958240676601E~13,
       D.Gamma.sf { shape = 1E~12, scale = 1.0 } 1.5),
      ("FDist(1e-6,5) sf 0.1", 8.223546984696924E~6,
       D.FDist.sf { d1 = 1E~6, d2 = 5.0 } 0.1),
      ("NegBinomial(1e-6,0.3) sf 0", 1.20397207955097E~6,
       D.NegBinomial.sf { r = 1E~6, p = 0.3 } 0),
      ("NegBinomial(2e-8,0.3) sf 0", 2.4079455796608622E~8,
       D.NegBinomial.sf { r = 2E~8, p = 0.3 } 0),
      ("Beta(1e-9,40) sf 1e-3", 2.692844763076988E~9,
       D.Beta.sf { alpha = 1E~9, beta = 40.0 } 0.001),
      ("Beta(40,1e-9) cdf through FDist", 1.0772448248926563E~8,
       D.FDist.cdf { d1 = 80.0, d2 = 1E~9 } 2.0),
      ("FDist(4.48,4.8e-11) sf 2e-9", 0.9999999999,
       D.FDist.sf { d1 = 4.481837967448194, d2 = 4.8472876381655184E~11 } 2.0798989545900934E~9)
    ]
    val largeRows = [
      ("ChiSquare(2e6) cdf 1.99e6", 2.749580359270071E~7,
       D.ChiSquare.cdf { df = 2E6 } 1.99E6),
      ("ChiSquare(2e6) sf 2.02e6", 1.0606997477586902E~23,
       D.ChiSquare.sf { df = 2E6 } 2.02E6),
      ("Gamma(2e6,1) sf 2e6", 0.49990596840248086,
       D.Gamma.sf { shape = 2E6, scale = 1.0 } 2E6),
      ("Gamma(1e5,1) sf 102000", 1.6506061359362835E~10,
       D.Gamma.sf { shape = 1E5, scale = 1.0 } 102000.0),
      ("FDist(2e9,4) sf 3", 0.1443048016503775,
       D.FDist.sf { d1 = 2E9, d2 = 4.0 } 3.0),
      ("FDist(2e9,4) cdf 0.3", 0.009756859303862785,
       D.FDist.cdf { d1 = 2E9, d2 = 4.0 } 0.3),
      ("Gamma(1e6,1) sf 1.02e6", 3.8098103227133604E~88,
       D.Gamma.sf { shape = 1E6, scale = 1.0 } 1.02E6),
      ("Gamma(2000,1) sf 2000", 0.49702645155579744,
       D.Gamma.sf { shape = 2000.0, scale = 1.0 } 2000.0),
      ("Gamma(2000,1) sf 2400", 1.9397484311216708E~17,
       D.Gamma.sf { shape = 2000.0, scale = 1.0 } 2400.0)
    ]
    val logRows = [
      ("StudentT(1) logPdf 1e200", ~922.1787670834676,
       D.StudentT.logPdf { df = 1.0 } 1E200),
      ("StudentT(1e-3) logPdf -1e300", ~699.0713524995408,
       D.StudentT.logPdf { df = 1E~3 } ~1E300),
      ("StudentT(0.01) pdf 1e160", 1.218926263199926E~164,
       D.StudentT.pdf { df = 0.01 } 1E160),
      ("StudentT(1e12) logPdf 2", ~2.918938533202923,
       D.StudentT.logPdf { df = 1E12 } 2.0),
      ("Gamma(1e9,1) logPdf 1.0001e9", ~16.280338138426213,
       D.Gamma.logPdf { shape = 1E9, scale = 1.0 } 1.0001E9)
    ]
    val momentsRows = [
      ("LogNormal(-1000,30) variance", 1.3838965267367376E~87,
       D.LogNormal.variance { mu = ~1000.0, sigma = 30.0 }),
      ("LogNormal(360,1e-5) variance", 4.9207009310019215E302,
       D.LogNormal.variance { mu = 360.0, sigma = 1E~5 }),
      ("LogNormal(1,1.5) variance", 595.036220697674,
       D.LogNormal.variance { mu = 1.0, sigma = 1.5 }),
      ("LogNormal(0,1e-6) kurtosis", 1.6000000000023E~11,
       D.LogNormal.kurtosis { mu = 0.0, sigma = 1E~6 }),
      ("LogNormal(0,1e-8) kurtosis", 1.6000000000000004E~15,
       D.LogNormal.kurtosis { mu = 0.0, sigma = 1E~8 }),
      ("LogNormal(0,0.5) kurtosis", 5.898445673784779,
       D.LogNormal.kurtosis { mu = 0.0, sigma = 0.5 }),
      ("Beta(1e-200,1e-190) skewness", 99999.99999,
       D.Beta.skewness { alpha = 1E~200, beta = 1E~190 }),
      ("Beta(1e160,2e160) kurtosis", ~1E~160,
       D.Beta.kurtosis { alpha = 1E160, beta = 2E160 })
    ]
    val entropyRows = [
      ("StudentT(1E12)", 1.4189385332056728,
       D.StudentT.entropy { df = 1E12 }),
      ("StudentT(1E15)", 1.4189385332046738,
       D.StudentT.entropy { df = 1E15 }),
      ("StudentT(0.001)", 1004.454699616561,
       D.StudentT.entropy { df = 0.001 }),
      ("Gamma(1E12,1)", 15.234449091168614,
       D.Gamma.entropy { shape = 1E12, scale = 1.0 }),
      ("Gamma(20.0,1)", 2.899928334598662,
       D.Gamma.entropy { shape = 20.0, scale = 1.0 }),
      ("Gamma(1e-5,1)", ~99988.06426375078,
       D.Gamma.entropy { shape = 1E~5, scale = 1.0 }),
      ("Beta(1e10,3e10)", ~11.624122329134948,
       D.Beta.entropy { alpha = 1E10, beta = 3E10 }),
      ("FDist(1e10,1e9)", ~8.548465703850034,
       D.FDist.entropy { d1 = 1E10, d2 = 1E9 }),
      ("FDist(1e-6,1e-6)", 16.201804919084577,
       D.FDist.entropy { d1 = 1E~6, d2 = 1E~6 }),
      ("Geometric(1e-15)", 35.538776394910684,
       D.Geometric.entropy { p = 1E~15 }),
      ("Geometric(0.0001)", 10.210290370309433,
       D.Geometric.entropy { p = 0.0001 }),
      ("Bernoulli(1e-20)", 4.705170185988091E~19,
       D.Bernoulli.entropy { p = 1E~20 }),
      ("NegBinomial(0.1,0.0001)", 5.049632262413006,
       D.NegBinomial.entropy { r = 0.1, p = 0.0001 }),
      ("NegBinomial(1e-6,0.001)", 0.00012412446104515388,
       D.NegBinomial.entropy { r = 1E~6, p = 0.001 }),
      ("NegBinomial(0.001,0.01)", 0.04615177916304191,
       D.NegBinomial.entropy { r = 0.001, p = 0.01 }),
      ("NegBinomial(30.0,0.001)", 10.015588145123964,
       D.NegBinomial.entropy { r = 30.0, p = 0.001 }),
      ("NegBinomial(0.1,1e-9)", 14.601537991832672,
       D.NegBinomial.entropy { r = 0.1, p = 1E~9 }),
      ("NegBinomial(2.0,1e-8)", 19.997896403853897,
       D.NegBinomial.entropy { r = 2.0, p = 1E~8 }),
      ("Binomial(1e7,0.5)", 8.784839178123887,
       D.Binomial.entropy { n = 10000000, p = 0.5 }),
      ("Binomial(1e9,0.999999)", 4.872732297907064,
       D.Binomial.entropy { n = 1000000000, p = 0.999999 }),
      ("Hypergeometric(1e6,4e5,5e5)", 6.919988953806929,
       D.Hypergeometric.entropy { total = 1000000, successes = 400000, draws = 500000 }),
      ("NegBinomial(2.5,1e-17)", 40.87389449040383,
       D.NegBinomial.entropy { r = 2.5, p = 1E~17 }),
      ("NegBinomial(2037.25,2.2e-15)", 38.978771997513505,
       D.NegBinomial.entropy { r = 2037.25, p = 2.2E~15 }),
      ("NegBinomial(1e+07,1e-9)", 30.20125216179691,
       D.NegBinomial.entropy { r = 10000000.0, p = 1E~9 }),
      ("NegBinomial(1600,9e-8)", 21.331065743046626,
       D.NegBinomial.entropy { r = 1600.0, p = 9E~8 }),
      ("NegBinomial(5e+07,9.9e-8)", 26.410851245546034,
       D.NegBinomial.entropy { r = 50000000.0, p = 9.9E~8 }),
      ("NegBinomial(1700,1.1e-7)", 21.16071960711212,
       D.NegBinomial.entropy { r = 1700.0, p = 1.1E~7 })
    ]

    fun table title tol rows =
      ( section (named title)
      ; List.app (fn (name, e, a) => check (named name) (close tol (e, a))) rows )
    val () = table "tails and quantiles far down the scale" 1E~11 tinyRows
    val () = table "sf at very small parameters" 1E~11 smallRows
    val () = table "tails at large parameters" 1E~11 largeRows
    val () = table "logPdf at extreme arguments" 1E~12 logRows
    val () = table "moments that once overflowed or cancelled" 1E~11 momentsRows
    val () = table "entropy at extreme parameters" 1E~11 entropyRows

    val () = section (named "quantiles beyond the range of the reals")
    val () = check (named "StudentT(0.01) quantile 1e-10 is ~inf")
               (Real.== (D.StudentT.quantile { df = 0.01 } 1E~10, ~inf))
    val () = check (named "FDist(0.01,0.01) quantile 1 - 1e-10 is inf")
               (Real.== (D.FDist.quantile { d1 = 0.01, d2 = 0.01 } (1.0 - 1E~10), inf))
    val () = check (named "FDist(0.01,0.01) quantile 1e-10 is 0")
               (Real.== (D.FDist.quantile { d1 = 0.01, d2 = 0.01 } 1E~10, 0.0))
    val () = check (named "Beta(1e-4,1e-4) quantiles are at the ends")
               (Real.== (D.Beta.quantile { alpha = 1E~4, beta = 1E~4 } 0.3, 0.0) andalso
                Real.== (D.Beta.quantile { alpha = 1E~4, beta = 1E~4 } 0.7, 1.0))
    val () = check (named "Beta(0.01,1): cdf + sf = 1 at 1e-20")
               (near 1E~13 (1.0, D.Beta.cdf { alpha = 0.01, beta = 1.0 } 1E~20
                                 + D.Beta.sf { alpha = 0.01, beta = 1.0 } 1E~20))

    val () = section (named "integer quantiles for q near 0 and 1")
    val () = List.app (fn (name, e, a) => checkInt (named name) (e, a))
      [ ("Hypergeometric(1e6,4e5,5e5) 1 - 1e-10", 201558,
         D.Hypergeometric.quantile { total = 1000000, successes = 400000, draws = 500000 }
           (1.0 - 1E~10)),
        ("Hypergeometric(1e6,4e5,5e5) 1e-10", 198442,
         D.Hypergeometric.quantile { total = 1000000, successes = 400000, draws = 500000 }
           1E~10),
        ("Poisson(4) 1 - 2^-53", 29, D.Poisson.quantile { lambda = 4.0 } q53),
        ("Poisson(4) 1 - 2^-52", 29, D.Poisson.quantile { lambda = 4.0 } q52),
        ("Binomial(100,0.01) 1 - 2^-53", 17, D.Binomial.quantile { n = 100, p = 0.01 } q53),
        ("Binomial(100,0.3) 1 - 1e-15", 69, D.Binomial.quantile { n = 100, p = 0.3 } (1.0 - 1E~15)),
        ("NegBinomial(2.5,0.2) 1 - 2^-53", 187, D.NegBinomial.quantile { r = 2.5, p = 0.2 } q53),
        ("NegBinomial(0.01,0.01) 1 - 2^-53", 2863, D.NegBinomial.quantile { r = 0.01, p = 0.01 } q53),
        ("Geometric(0.125) 1 - 2^-53", 275, D.Geometric.quantile { p = 0.125 } q53),
        ("Hypergeometric(60,25,18) 1 - 2^-53", 18, D.Hypergeometric.quantile { total = 60, successes = 25, draws = 18 } q53),
        ("Binomial(2000,0.01) 1 - 2^-53", 66, D.Binomial.quantile { n = 2000, p = 0.01 } q53),
        ("Poisson(120.5) 1 - 2^-53", 221, D.Poisson.quantile { lambda = 120.5 } q53),
        ("Poisson(120.5) 1e-300", 0, D.Poisson.quantile { lambda = 120.5 } 1E~300),
        ("Binomial(2000,0.5) 1e-300", 223, D.Binomial.quantile { n = 2000, p = 0.5 } 1E~300),
        ("Hypergeometric(1e6,4e5,5e5) 1 - 2^-53", 202011, D.Hypergeometric.quantile { total = 1000000, successes = 400000, draws = 500000 } q53) ]
    (* P(X <= 0) = 2^-10 and P(X <= 1) = 11 / 2^10 exactly *)
    val () = check (named "exact ties go to the smaller k")
               (D.Binomial.quantile { n = 10, p = 0.5 } (1.0 / 1024.0) = 0 andalso
                D.Binomial.quantile { n = 10, p = 0.5 } (11.0 / 1024.0) = 1 andalso
                D.Binomial.quantile { n = 10, p = 0.5 } (1013.0 / 1024.0) = 8 andalso
                D.Categorical.quantile (Vector.fromList [1.0, 1.0, 1.0, 1.0]) 0.75 = 2)
    (* a total that rounding takes to 1 before the small last weight *)
    val () = check (named "Categorical: a last weight of 1e-16 is not lost")
               (D.Categorical.quantile (Vector.fromList [1.0, 1.5E~16]) q53 = 1 andalso
                D.Categorical.quantile (Vector.fromList [1.0, 1E~20]) q53 = 0)
    val () = check (named "Bernoulli: p below an ulp of 1")
               (D.Bernoulli.quantile { p = 1E~20 } 1.0 = 1 andalso
                D.Bernoulli.quantile { p = 1E~20 } q53 = 0 andalso
                D.Bernoulli.quantile { p = 0.75 } 0.25 = 0 andalso
                D.Bernoulli.quantile { p = 0.75 } 0.2500001 = 1)

    val () = section (named "supports of degenerate distributions")
    val zeros = Vector.fromList [0.0, 1.0, 1.0, 0.0]
    val () = check (named "support is where the mass is")
               (D.Binomial.support { n = 10, p = 0.0 } = (0, SOME 0) andalso
                D.Binomial.support { n = 10, p = 1.0 } = (10, SOME 10) andalso
                D.Poisson.support { lambda = 0.0 } = (0, SOME 0) andalso
                D.Poisson.support { lambda = 0.1 } = (0, NONE) andalso
                D.Bernoulli.support { p = 0.0 } = (0, SOME 0) andalso
                D.Bernoulli.support { p = 1.0 } = (1, SOME 1) andalso
                D.Geometric.support { p = 1.0 } = (0, SOME 0) andalso
                D.NegBinomial.support { r = 2.0, p = 1.0 } = (0, SOME 0) andalso
                D.Categorical.support zeros = (1, SOME 2))
    val () = check (named "quantile 0 and 1 are the ends of the support")
               (D.Binomial.quantile { n = 10, p = 0.0 } 1.0 = 0 andalso
                D.Binomial.quantile { n = 10, p = 1.0 } 0.0 = 10 andalso
                D.Bernoulli.quantile { p = 0.0 } 1.0 = 0 andalso
                D.Bernoulli.quantile { p = 1.0 } 0.0 = 1 andalso
                D.Categorical.quantile zeros 0.0 = 1 andalso
                D.Categorical.quantile zeros 1.0 = 2)

    val () = section (named "weights near the largest real")
    val heavy = Vector.fromList [8E307, 8E307, 1E306]
    val table = D.Categorical.prepare heavy
    fun share draws =
      real (List.length (List.filter (fn k => k = 0) draws)) / 20000.0
    (* 80/161, standard deviation 0.0035 *)
    fun fair (draws, _) = near 0.015 (80.0 / 161.0, share draws)
    val () = check (named "Categorical draws from weights whose product overflows")
               (fair (D.Categorical.sampleWithN table 20000 seed0) andalso
                fair (D.Categorical.sampleN heavy 20000 seed0))

    val () = section (named "entropy ends at any parameter")
    val () = check (named "NegBinomial entropies at the limits of the reals")
               (List.all Real.isFinite
                  [ D.NegBinomial.entropy { r = 1E300, p = 0.04 },
                    D.NegBinomial.entropy { r = 2.5, p = 1E~307 },
                    D.NegBinomial.entropy { r = 1E15, p = 5E~7 },
                    D.NegBinomial.entropy { r = 1E16, p = 1.0 - 1E~10 },
                    D.NegBinomial.entropy { r = 1E~18, p = 1E~300 } ])
    val () = checkDomain "NegBinomial(0.5,1e-301) entropy is refused"
               (fn () => ignore (D.NegBinomial.entropy { r = 0.5, p = 1E~301 }))
  in () end

  (* ---------------- invalid parameters ---------------- *)

  fun domains () =
  let
    val () = section (named "invalid parameters raise Domain from every function")
    fun bad name (calls : (unit -> unit) list) =
      check (named (name ^ " is refused by all " ^ Int.toString (length calls)))
            (List.all isDomain calls)
    val s = seed0
    val () = bad "Normal sigma=0" (CNormal.calls { mu = 0.0, sigma = 0.0 } s)
    val () = bad "Normal mu=inf" (CNormal.calls { mu = inf, sigma = 1.0 } s)
    val () = bad "Gamma shape=-1" (CGamma.calls { shape = ~1.0, scale = 1.0 } s)
    val () = bad "Gamma scale=nan" (CGamma.calls { shape = 1.0, scale = nan } s)
    val () = bad "Beta alpha=0" (CBeta.calls { alpha = 0.0, beta = 1.0 } s)
    val () = bad "Beta beta=inf" (CBeta.calls { alpha = 1.0, beta = inf } s)
    val () = bad "Uniform lo=hi" (CUniform.calls { lo = 1.0, hi = 1.0 } s)
    val () = bad "Uniform lo>hi" (CUniform.calls { lo = 2.0, hi = 1.0 } s)
    val () = bad "Uniform hi=inf" (CUniform.calls { lo = 0.0, hi = inf } s)
    val () = bad "Uniform lo=nan" (CUniform.calls { lo = nan, hi = 1.0 } s)
    val () = bad "Uniform width overflows"
                 (CUniform.calls { lo = ~1.5E308, hi = 1.5E308 } s)
    val () = bad "Exponential rate=0" (CExponential.calls { rate = 0.0 } s)
    val () = bad "Exponential rate=nan" (CExponential.calls { rate = nan } s)
    val () = bad "LogNormal sigma=-1" (CLogNormal.calls { mu = 0.0, sigma = ~1.0 } s)
    val () = bad "LogNormal mu=nan" (CLogNormal.calls { mu = nan, sigma = 1.0 } s)
    val () = bad "ChiSquare df=0" (CChiSquare.calls { df = 0.0 } s)
    val () = bad "ChiSquare df=inf" (CChiSquare.calls { df = inf } s)
    val () = bad "StudentT df=0" (CStudentT.calls { df = 0.0 } s)
    val () = bad "StudentT df=nan" (CStudentT.calls { df = nan } s)
    val () = bad "FDist d1=0" (CFDist.calls { d1 = 0.0, d2 = 1.0 } s)
    val () = bad "FDist d2=-2" (CFDist.calls { d1 = 1.0, d2 = ~2.0 } s)
    val () = bad "Poisson lambda=-1" (KPoisson.calls { lambda = ~1.0 } s)
    val () = bad "Poisson lambda=inf" (KPoisson.calls { lambda = inf } s)
    val () = bad "Binomial n=-1" (KBinomial.calls { n = ~1, p = 0.5 } s)
    val () = bad "Binomial p=nan" (KBinomial.calls { n = 3, p = nan } s)
    val () = bad "Bernoulli p=-0.1" (KBernoulli.calls { p = ~0.1 } s)
    val () = bad "Bernoulli p=nan" (KBernoulli.calls { p = nan } s)
    val () = bad "Geometric p=0" (KGeometric.calls { p = 0.0 } s)
    val () = bad "Geometric p=1.1" (KGeometric.calls { p = 1.1 } s)
    val () = bad "Geometric p=nan" (KGeometric.calls { p = nan } s)
    val () = bad "NegBinomial r=0" (KNegBinomial.calls { r = 0.0, p = 0.5 } s)
    val () = bad "NegBinomial p=0" (KNegBinomial.calls { r = 1.0, p = 0.0 } s)
    val () = bad "NegBinomial r=inf" (KNegBinomial.calls { r = inf, p = 0.5 } s)
    val () = bad "Hypergeometric successes>total"
                 (KHypergeometric.calls { total = 5, successes = 6, draws = 1 } s)
    val () = bad "Hypergeometric draws>total"
                 (KHypergeometric.calls { total = 5, successes = 1, draws = 6 } s)
    val () = bad "Hypergeometric negative"
                 (KHypergeometric.calls { total = 5, successes = ~1, draws = 2 } s)
    val () = bad "DiscreteUniform lo>hi" (KDiscreteUniform.calls { lo = 3, hi = 2 } s)
    val () = bad "Categorical empty" (KCategorical.calls (Vector.fromList []) s)
    val () = bad "Categorical negative weight"
                 (KCategorical.calls (Vector.fromList [1.0, ~0.5]) s)
    val () = bad "Categorical nan weight"
                 (KCategorical.calls (Vector.fromList [1.0, nan]) s)
    val () = bad "Categorical all zero"
                 (KCategorical.calls (Vector.fromList [0.0, 0.0]) s)
    val () = bad "Categorical sum overflows"
                 (KCategorical.calls (Vector.fromList [1E308, 1E308]) s)
    val () = bad "Categorical.prepare and sampleFast too"
               [ fn () => ignore (D.Categorical.prepare (Vector.fromList [])),
                 fn () => ignore (D.Categorical.prepare (Vector.fromList [inf])),
                 fn () => ignore (D.Binomial.sampleFast { n = ~1, p = 0.5 } s),
                 fn () => ignore (D.Binomial.sampleFast { n = 3, p = 1.5 } s),
                 fn () => ignore (D.Binomial.sampleFastN { n = 3, p = nan } 0 s),
                 fn () => ignore (D.Binomial.sampleFastN { n = 3, p = 0.5 } ~1 s),
                 fn () => ignore (D.Categorical.sampleWithN
                                    (D.Categorical.prepare weights) ~1 s) ]
    val () = section (named "valid extreme parameters raise nothing")
    (* every function of every distribution, at parameters near the limits of
       the reals and the ints: anything may come back, but only as a value or
       as Domain *)
    fun tame (calls : (unit -> unit) list) =
      List.all (fn f => (f (); true) handle D.Domain _ => true | _ => false) calls
    val big = !maxIntRef
    val () = check (named "no exception but Domain escapes")
      (List.all tame
         [ CNormal.calls { mu = 1E308, sigma = 1E308 } s,
           CNormal.calls { mu = ~1E308, sigma = 4.9E~324 } s,
           CGamma.calls { shape = 4.9E~324, scale = 1E308 } s,
           CGamma.calls { shape = 1E15, scale = 1E~300 } s,
           CBeta.calls { alpha = 1E~300, beta = 1E300 } s,
           CBeta.calls { alpha = 1E300, beta = 1E300 } s,
           CUniform.calls { lo = ~1E308, hi = 7E307 } s,
           CExponential.calls { rate = 1E308 } s,
           CExponential.calls { rate = 4.9E~324 } s,
           CLogNormal.calls { mu = 700.0, sigma = 1E154 } s,
           CChiSquare.calls { df = 1E~300 } s,
           CChiSquare.calls { df = 1E300 } s,
           CStudentT.calls { df = 1E~300 } s,
           CStudentT.calls { df = 1E300 } s,
           CFDist.calls { d1 = 1E~300, d2 = 1E300 } s,
           CFDist.calls { d1 = 1E300, d2 = 1E~300 } s,
           KPoisson.calls { lambda = 1E308 } s,
           KPoisson.calls { lambda = 4.9E~324 } s,
           KBernoulli.calls { p = 4.9E~324 } s,
           KGeometric.calls { p = 4.9E~324 } s,
           KNegBinomial.calls { r = 1E300, p = 1E~300 } s,
           KNegBinomial.calls { r = 1E~300, p = 1.0 } s,
           KHypergeometric.calls { total = 3, successes = 3, draws = 3 } s,
           KDiscreteUniform.calls { lo = !minIntRef, hi = big } s,
           KCategorical.calls (Vector.fromList [4.9E~324, 1E300]) s ])
  in () end

  (* ---------------- large inputs ---------------- *)

  fun large () =
  let
    val () = section (named "large inputs")
    val n = 200000
    val (xs, _) = D.Normal.sampleN { mu = 0.0, sigma = 1.0 } n seed0
    val () = check (named "Normal.sampleN 200000")
               (length xs = n andalso
                Real.abs (List.foldl (op +) 0.0 xs / real n) < 0.01)
    val (ks, _) = D.Binomial.sampleFastN { n = 1000, p = 0.3 } n seed0
    val () = check (named "Binomial.sampleFastN 200000")
               (length ks = n andalso
                Real.abs (real (List.foldl (op +) 0 ks) / real n - 300.0) < 0.2)
    (* 100,000 weights 1, 2, 1, 2, ...: odd indices carry 2/3 of the mass *)
    val m = 100000
    val w = Vector.tabulate (m, fn i => if i mod 2 = 0 then 1.0 else 2.0)
    val t = D.Categorical.prepare w
    val (js, _) = D.Categorical.sampleWithN t n seed0
    val odd = List.foldl (fn (j, c) => if j mod 2 = 1 then c + 1 else c) 0 js
    (* 133,333 expected, standard deviation 211 *)
    val () = check (named "Categorical with 100000 weights: alias draws")
               (List.all (fn j => j >= 0 andalso j < m) js andalso
                Real.abs (real odd - real n * 2.0 / 3.0) < 850.0)
    val () = check (named "Categorical with 100000 weights: cdf, sf, quantile, moments")
               (near 1E~12 (0.5, D.Categorical.cdf w (m div 2 - 1)) andalso
                near 1E~12 (0.5, D.Categorical.sf w (m div 2 - 1)) andalso
                D.Categorical.quantile w 0.5 = m div 2 - 1 andalso
                D.Categorical.quantile w 1.0 = m - 1 andalso
                near 1E~6 (real m / 2.0 - 1.0 / 3.0, D.Categorical.mean w) andalso
                near 1E~9 (Math.ln (real m) - 2.0 * Math.ln 2.0 / 3.0 + Math.ln 1.5,
                           D.Categorical.entropy w) andalso
                (* close to a uniform on 0 .. m-1: variance (m^2 - 1) / 12 *)
                close 1E~6 (real m * real m / 12.0, D.Categorical.variance w) andalso
                Real.abs (D.Categorical.skewness w) < 1E~4 andalso
                near 1E~4 (~1.2, D.Categorical.kurtosis w) andalso
                D.Categorical.mode w = 1 andalso
                D.Categorical.support w = (0, SOME (m - 1)) andalso
                close 1E~12 (2.0 / (1.5 * real m), D.Categorical.pdf w (m - 1)) andalso
                close 1E~12 (Math.ln (2.0 / (1.5 * real m)), D.Categorical.logPdf w (m - 1)))
    (* 300,000 Poisson(3) draws through the generic list builder *)
    val (ps, _) = D.Poisson.sampleN { lambda = 3.0 } 300000 seed0
    val () = check (named "Poisson.sampleN 300000")
               (length ps = 300000 andalso
                Real.abs (real (List.foldl (op +) 0 ps) / 300000.0 - 3.0) < 0.02)
    val h : D.Hypergeometric.param =
      { total = 1000000, successes = 400000, draws = 500000 }
    val () = check (named "Hypergeometric(1e6,4e5,5e5): 400001-point support")
               (near 1E~6 (1.0, D.Hypergeometric.cdf h 200000 + D.Hypergeometric.sf h 200000)
                andalso D.Hypergeometric.mode h = 200000
                andalso Real.abs (real (D.Hypergeometric.quantile h 0.5) - 200000.0) <= 1.0)
  in () end

  fun run () =
    ( if tag = "" then (tables (); shapes (); particulars (); hard (); domains (); large ())
      else ()
    ; samplers () )
end

structure ExtTests = ExtTestsFn (structure D = Distrib
                                 structure R = SplitMix64
                                 val tag = "")

(* the same sampler checks through a second generator *)
structure DistribXoshiro = DistribFn (Xoshiro256ss)
structure ExtTestsXoshiro = ExtTestsFn (structure D = DistribXoshiro
                                        structure R = Xoshiro256ss
                                        val tag = "Xoshiro256ss")

(* Callers that hold many real results at once. While the moment functions
   could be inlined, Poly/ML 5.9.2 on arm64 failed to compile most of these
   ("asFPReg raised while compiling"), so what is tested is first of all that
   this structure compiles. It names `Distrib` directly: through a functor
   argument nothing is inlined. *)
(* The semicolons matter. They make Poly/ML compile this structure on its own;
   compiled together with its callers it does not show the failure. *)
;
structure MomentShapes =
struct
  fun mNormal p =
    (Distrib.Normal.mean p, Distrib.Normal.variance p, Distrib.Normal.skewness p,
     Distrib.Normal.kurtosis p, Distrib.Normal.entropy p)
  fun mGamma p =
    (Distrib.Gamma.mean p, Distrib.Gamma.variance p, Distrib.Gamma.skewness p,
     Distrib.Gamma.kurtosis p, Distrib.Gamma.entropy p)
  fun mBeta p =
    (Distrib.Beta.mean p, Distrib.Beta.variance p, Distrib.Beta.skewness p,
     Distrib.Beta.kurtosis p, Distrib.Beta.entropy p)
  fun mUniform p =
    (Distrib.Uniform.mean p, Distrib.Uniform.variance p, Distrib.Uniform.skewness p,
     Distrib.Uniform.kurtosis p, Distrib.Uniform.entropy p)
  fun mExponential p =
    (Distrib.Exponential.mean p, Distrib.Exponential.variance p, Distrib.Exponential.skewness p,
     Distrib.Exponential.kurtosis p, Distrib.Exponential.entropy p)
  fun mLogNormal p =
    (Distrib.LogNormal.mean p, Distrib.LogNormal.variance p, Distrib.LogNormal.skewness p,
     Distrib.LogNormal.kurtosis p, Distrib.LogNormal.entropy p)
  fun mChiSquare p =
    (Distrib.ChiSquare.mean p, Distrib.ChiSquare.variance p, Distrib.ChiSquare.skewness p,
     Distrib.ChiSquare.kurtosis p, Distrib.ChiSquare.entropy p)
  fun mStudentT p =
    (Distrib.StudentT.mean p, Distrib.StudentT.variance p, Distrib.StudentT.skewness p,
     Distrib.StudentT.kurtosis p, Distrib.StudentT.entropy p)
  fun mFDist p =
    (Distrib.FDist.mean p, Distrib.FDist.variance p, Distrib.FDist.skewness p,
     Distrib.FDist.kurtosis p, Distrib.FDist.entropy p)
  fun mPoisson p =
    (Distrib.Poisson.mean p, Distrib.Poisson.variance p, Distrib.Poisson.skewness p,
     Distrib.Poisson.kurtosis p, Distrib.Poisson.entropy p)
  fun mBinomial p =
    (Distrib.Binomial.mean p, Distrib.Binomial.variance p, Distrib.Binomial.skewness p,
     Distrib.Binomial.kurtosis p, Distrib.Binomial.entropy p)
  fun mBernoulli p =
    (Distrib.Bernoulli.mean p, Distrib.Bernoulli.variance p, Distrib.Bernoulli.skewness p,
     Distrib.Bernoulli.kurtosis p, Distrib.Bernoulli.entropy p)
  fun mGeometric p =
    (Distrib.Geometric.mean p, Distrib.Geometric.variance p, Distrib.Geometric.skewness p,
     Distrib.Geometric.kurtosis p, Distrib.Geometric.entropy p)
  fun mNegBinomial p =
    (Distrib.NegBinomial.mean p, Distrib.NegBinomial.variance p, Distrib.NegBinomial.skewness p,
     Distrib.NegBinomial.kurtosis p, Distrib.NegBinomial.entropy p)
  fun mHypergeometric p =
    (Distrib.Hypergeometric.mean p, Distrib.Hypergeometric.variance p, Distrib.Hypergeometric.skewness p,
     Distrib.Hypergeometric.kurtosis p, Distrib.Hypergeometric.entropy p)
  fun mDiscreteUniform p =
    (Distrib.DiscreteUniform.mean p, Distrib.DiscreteUniform.variance p, Distrib.DiscreteUniform.skewness p,
     Distrib.DiscreteUniform.kurtosis p, Distrib.DiscreteUniform.entropy p)
  fun mCategorical p =
    (Distrib.Categorical.mean p, Distrib.Categorical.variance p, Distrib.Categorical.skewness p,
     Distrib.Categorical.kurtosis p, Distrib.Categorical.entropy p)
  fun betaList p =
    [ Distrib.Beta.mean p, Distrib.Beta.variance p, Distrib.Beta.kurtosis p,
      Distrib.Beta.entropy p ]
  fun gammaRecord p =
    { mean = Distrib.Gamma.mean p, variance = Distrib.Gamma.variance p,
      skewness = Distrib.Gamma.skewness p, kurtosis = Distrib.Gamma.kurtosis p,
      entropy = Distrib.Gamma.entropy p, mode = Distrib.Gamma.mode p }
  fun mixed (a, b, c, d, e) =
    (Distrib.Poisson.entropy a, Distrib.ChiSquare.skewness b,
     Distrib.Beta.kurtosis c, Distrib.FDist.variance d,
     Distrib.Categorical.entropy e)
  (* two shapes that did not compile while the moments were inlined *)
  fun betaFive p =
    (Distrib.Beta.entropy p, Distrib.Beta.mean p, Distrib.Beta.variance p,
     Distrib.Beta.mean p, Distrib.Beta.skewness p)
  fun gammaFive p =
    (Distrib.Gamma.kurtosis p, Distrib.Gamma.mean p, Distrib.Gamma.variance p,
     Distrib.Gamma.variance p, Distrib.Gamma.entropy p)
  fun negBinomialEight p =
    (Distrib.NegBinomial.mean p, Distrib.NegBinomial.variance p,
     Distrib.NegBinomial.skewness p, Distrib.NegBinomial.kurtosis p,
     Distrib.NegBinomial.entropy p, Distrib.NegBinomial.mean p,
     Distrib.NegBinomial.variance p, Distrib.NegBinomial.kurtosis p)
end
;
structure CallerShapes =
struct
  open MomentShapes

  fun same ((a, b, c, d, e), fs, p) =
    ListPair.allEq (fn (x : real, f) => Real.== (x, f p)) ([a, b, c, d, e], fs)

  fun run () =
    let
      val () = Harness.section "several moments in one expression"
      fun ok name b = Harness.check (name ^ " moments as one tuple") b
      val bp = { alpha = 2.0, beta = 3.0 } and gp = { shape = 3.0, scale = 2.0 }
      val () = ok "Beta, repeated"
        (same (betaFive bp,
               [Distrib.Beta.entropy, Distrib.Beta.mean, Distrib.Beta.variance,
                Distrib.Beta.mean, Distrib.Beta.skewness], bp))
      val () = ok "Gamma, repeated"
        (same (gammaFive gp,
               [Distrib.Gamma.kurtosis, Distrib.Gamma.mean, Distrib.Gamma.variance,
                Distrib.Gamma.variance, Distrib.Gamma.entropy], gp))
      val () = ok "Normal"
        (same (mNormal { mu = 1.0, sigma = 2.0 },
               [Distrib.Normal.mean,
                Distrib.Normal.variance,
                Distrib.Normal.skewness,
                Distrib.Normal.kurtosis,
                Distrib.Normal.entropy],
               { mu = 1.0, sigma = 2.0 }))
      val () = ok "Gamma"
        (same (mGamma { shape = 3.0, scale = 2.0 },
               [Distrib.Gamma.mean,
                Distrib.Gamma.variance,
                Distrib.Gamma.skewness,
                Distrib.Gamma.kurtosis,
                Distrib.Gamma.entropy],
               { shape = 3.0, scale = 2.0 }))
      val () = ok "Beta"
        (same (mBeta { alpha = 2.0, beta = 3.0 },
               [Distrib.Beta.mean,
                Distrib.Beta.variance,
                Distrib.Beta.skewness,
                Distrib.Beta.kurtosis,
                Distrib.Beta.entropy],
               { alpha = 2.0, beta = 3.0 }))
      val () = ok "Uniform"
        (same (mUniform { lo = 0.0, hi = 2.0 },
               [Distrib.Uniform.mean,
                Distrib.Uniform.variance,
                Distrib.Uniform.skewness,
                Distrib.Uniform.kurtosis,
                Distrib.Uniform.entropy],
               { lo = 0.0, hi = 2.0 }))
      val () = ok "Exponential"
        (same (mExponential { rate = 2.0 },
               [Distrib.Exponential.mean,
                Distrib.Exponential.variance,
                Distrib.Exponential.skewness,
                Distrib.Exponential.kurtosis,
                Distrib.Exponential.entropy],
               { rate = 2.0 }))
      val () = ok "LogNormal"
        (same (mLogNormal { mu = 0.0, sigma = 0.5 },
               [Distrib.LogNormal.mean,
                Distrib.LogNormal.variance,
                Distrib.LogNormal.skewness,
                Distrib.LogNormal.kurtosis,
                Distrib.LogNormal.entropy],
               { mu = 0.0, sigma = 0.5 }))
      val () = ok "ChiSquare"
        (same (mChiSquare { df = 3.0 },
               [Distrib.ChiSquare.mean,
                Distrib.ChiSquare.variance,
                Distrib.ChiSquare.skewness,
                Distrib.ChiSquare.kurtosis,
                Distrib.ChiSquare.entropy],
               { df = 3.0 }))
      val () = ok "StudentT"
        (same (mStudentT { df = 9.0 },
               [Distrib.StudentT.mean,
                Distrib.StudentT.variance,
                Distrib.StudentT.skewness,
                Distrib.StudentT.kurtosis,
                Distrib.StudentT.entropy],
               { df = 9.0 }))
      val () = ok "FDist"
        (same (mFDist { d1 = 5.0, d2 = 12.0 },
               [Distrib.FDist.mean,
                Distrib.FDist.variance,
                Distrib.FDist.skewness,
                Distrib.FDist.kurtosis,
                Distrib.FDist.entropy],
               { d1 = 5.0, d2 = 12.0 }))
      val () = ok "Poisson"
        (same (mPoisson { lambda = 3.0 },
               [Distrib.Poisson.mean,
                Distrib.Poisson.variance,
                Distrib.Poisson.skewness,
                Distrib.Poisson.kurtosis,
                Distrib.Poisson.entropy],
               { lambda = 3.0 }))
      val () = ok "Binomial"
        (same (mBinomial { n = 9, p = 0.3 },
               [Distrib.Binomial.mean,
                Distrib.Binomial.variance,
                Distrib.Binomial.skewness,
                Distrib.Binomial.kurtosis,
                Distrib.Binomial.entropy],
               { n = 9, p = 0.3 }))
      val () = ok "Bernoulli"
        (same (mBernoulli { p = 0.3 },
               [Distrib.Bernoulli.mean,
                Distrib.Bernoulli.variance,
                Distrib.Bernoulli.skewness,
                Distrib.Bernoulli.kurtosis,
                Distrib.Bernoulli.entropy],
               { p = 0.3 }))
      val () = ok "Geometric"
        (same (mGeometric { p = 0.3 },
               [Distrib.Geometric.mean,
                Distrib.Geometric.variance,
                Distrib.Geometric.skewness,
                Distrib.Geometric.kurtosis,
                Distrib.Geometric.entropy],
               { p = 0.3 }))
      val () = ok "NegBinomial"
        (same (mNegBinomial { r = 2.5, p = 0.3 },
               [Distrib.NegBinomial.mean,
                Distrib.NegBinomial.variance,
                Distrib.NegBinomial.skewness,
                Distrib.NegBinomial.kurtosis,
                Distrib.NegBinomial.entropy],
               { r = 2.5, p = 0.3 }))
      val () = ok "Hypergeometric"
        (same (mHypergeometric { total = 9, successes = 4, draws = 5 },
               [Distrib.Hypergeometric.mean,
                Distrib.Hypergeometric.variance,
                Distrib.Hypergeometric.skewness,
                Distrib.Hypergeometric.kurtosis,
                Distrib.Hypergeometric.entropy],
               { total = 9, successes = 4, draws = 5 }))
      val () = ok "DiscreteUniform"
        (same (mDiscreteUniform { lo = 1, hi = 6 },
               [Distrib.DiscreteUniform.mean,
                Distrib.DiscreteUniform.variance,
                Distrib.DiscreteUniform.skewness,
                Distrib.DiscreteUniform.kurtosis,
                Distrib.DiscreteUniform.entropy],
               { lo = 1, hi = 6 }))
      val () = ok "Categorical"
        (same (mCategorical (Vector.fromList [1.0, 2.0, 3.0]),
               [Distrib.Categorical.mean,
                Distrib.Categorical.variance,
                Distrib.Categorical.skewness,
                Distrib.Categorical.kurtosis,
                Distrib.Categorical.entropy],
               (Vector.fromList [1.0, 2.0, 3.0])))
      val beta = { alpha = 2.0, beta = 3.0 }
      val (h, _, _, _, _) =
        mixed ({ lambda = 3.0 }, { df = 3.0 }, beta, { d1 = 5.0, d2 = 12.0 },
               Vector.fromList [1.0, 1.0])
      val (_, _, _, _, _, a, _, _) = negBinomialEight { r = 2.0, p = 0.5 }
    in
      Harness.check "a list, a record, and a mix of distributions"
        (List.length (betaList beta) = 4
         andalso Real.== (#mean (gammaRecord { shape = 3.0, scale = 2.0 }), 6.0)
         andalso Real.== (h, Distrib.Poisson.entropy { lambda = 3.0 })
         andalso Real.== (a, 2.0))
    end
end
