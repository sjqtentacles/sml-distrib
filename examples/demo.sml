(* demo.sml - probability distributions with pdf/cdf and pure random
   sampling via sml-prng's SplitMix64 generator. Deterministic: reals are
   formatted with Real.fmt (FIX n), never Real.toString, and the initial
   rng comes from a literal seed rather than any environment or
   wall-clock source. *)

structure D = Distrib

fun fz x = if Real.== (x, 0.0) then 0.0 else x
fun fmt x = Real.fmt (StringCvt.FIX (SOME 6)) (fz x)

val rng0 = SplitMix64.seed 0wx2545F4914F6CDD1D

val () = print "Normal(mu=0, sigma=1):\n"
val nparam = { mu = 0.0, sigma = 1.0 }
val () = print ("  pdf 0.0  = " ^ fmt (D.Normal.pdf nparam 0.0) ^ "\n")
val () = print ("  pdf 1.0  = " ^ fmt (D.Normal.pdf nparam 1.0) ^ "\n")
val () = print ("  cdf 1.96 = " ^ fmt (D.Normal.cdf nparam 1.96) ^ "\n")
val (n1, rng1) = D.Normal.sample nparam rng0
val (n2, rng2) = D.Normal.sample nparam rng1
val () = print ("  sample 1 = " ^ fmt n1 ^ "\n")
val () = print ("  sample 2 = " ^ fmt n2 ^ "\n")

val () = print "\nGamma(shape=2, scale=2):\n"
val gparam = { shape = 2.0, scale = 2.0 }
val () = print ("  pdf 3.0  = " ^ fmt (D.Gamma.pdf gparam 3.0) ^ "\n")
val () = print ("  cdf 3.0  = " ^ fmt (D.Gamma.cdf gparam 3.0) ^ "\n")
val (g1, rng3) = D.Gamma.sample gparam rng2
val () = print ("  sample 1 = " ^ fmt g1 ^ "\n")

val () = print "\nPoisson(lambda=4):\n"
val pparam = { lambda = 4.0 }
val () = print ("  pdf 4    = " ^ fmt (D.Poisson.pdf pparam 4) ^ "\n")
val () = print ("  cdf 4    = " ^ fmt (D.Poisson.cdf pparam 4) ^ "\n")
val (k1, rng4) = D.Poisson.sample pparam rng3
val (k2, _)    = D.Poisson.sample pparam rng4
val () = print ("  sample 1 = " ^ Int.toString k1 ^ "\n")
val () = print ("  sample 2 = " ^ Int.toString k2 ^ "\n")

(* ---- tails, quantiles and moments ---- *)

fun sci x = Real.fmt (StringCvt.SCI (SOME 4)) x

val () = print "\nTails and quantiles:\n"
val () = print ("  1 - Normal cdf 9.0          = " ^ sci (1.0 - D.Normal.cdf nparam 9.0) ^ "\n")
val () = print ("  Normal sf 9.0               = " ^ sci (D.Normal.sf nparam 9.0) ^ "\n")
val () = print ("  Normal logPdf 40.0          = " ^ fmt (D.Normal.logPdf nparam 40.0) ^ "\n")
val () = print ("  Normal quantile 0.975       = " ^ fmt (D.Normal.quantile nparam 0.975) ^ "\n")
val () = print ("  StudentT(10) quantile 0.975 = " ^ fmt (D.StudentT.quantile { df = 10.0 } 0.975) ^ "\n")
val () = print ("  ChiSquare(3) quantile 0.95  = " ^ fmt (D.ChiSquare.quantile { df = 3.0 } 0.95) ^ "\n")
val () = print ("  FDist(3,20) sf 3.0          = " ^ fmt (D.FDist.sf { d1 = 3.0, d2 = 20.0 } 3.0) ^ "\n")
val () = print ("  Gamma(2,2) quantile 0.5     = " ^ fmt (D.Gamma.quantile gparam 0.5) ^ "\n")
val () = print ("  Beta(2,5) quantile 0.9      = " ^ fmt (D.Beta.quantile { alpha = 2.0, beta = 5.0 } 0.9) ^ "\n")

(* Anything matching CONTINUOUS can be summarised by the same code. *)
functor Describe (C : CONTINUOUS) =
struct
  fun line name (p : C.param) =
    print ("  " ^ name ^ ": mean " ^ fmt (C.mean p) ^ ", variance "
           ^ fmt (C.variance p) ^ ", median " ^ fmt (C.quantile p 0.5)
           ^ ", entropy " ^ fmt (C.entropy p) ^ "\n")
end
structure DescribeGamma = Describe (D.Gamma)
structure DescribeLogNormal = Describe (D.LogNormal)
structure DescribeExponential = Describe (D.Exponential)
structure DescribeUniform = Describe (D.Uniform)

val () = print "\nMoments:\n"
val () = DescribeGamma.line "Gamma(2,2)" gparam
val () = DescribeLogNormal.line "LogNormal(0,0.5)" { mu = 0.0, sigma = 0.5 }
val () = DescribeExponential.line "Exponential(4)" { rate = 4.0 }
val () = DescribeUniform.line "Uniform(-1,3)" { lo = ~1.0, hi = 3.0 }
val () = print ("  Gamma(2,2) skewness " ^ fmt (D.Gamma.skewness gparam)
                ^ ", excess kurtosis " ^ fmt (D.Gamma.kurtosis gparam)
                ^ ", mode " ^ fmt (D.Gamma.mode gparam) ^ "\n")

(* ---- discrete distributions ---- *)

fun ints ks = String.concatWith " " (List.map Int.toString ks)
val rngB = SplitMix64.seed 0wx1234ABCD

val () = print "\nDiscrete:\n"
val hand = { total = 52, successes = 13, draws = 5 }
val () = print ("  Hypergeometric(52,13,5) pdf 2    = " ^ fmt (D.Hypergeometric.pdf hand 2) ^ "\n")
val () = print ("  Hypergeometric(52,13,5) sf 2     = " ^ fmt (D.Hypergeometric.sf hand 2) ^ "\n")
val nb = { r = 3.0, p = 0.25 }
val () = print ("  NegBinomial(3,0.25) cdf 5        = " ^ fmt (D.NegBinomial.cdf nb 5) ^ "\n")
val () = print ("  NegBinomial(3,0.25) quantile 0.9 = " ^ Int.toString (D.NegBinomial.quantile nb 0.9) ^ "\n")
val () = print ("  Geometric(0.2) mean              = " ^ fmt (D.Geometric.mean { p = 0.2 }) ^ "\n")
val () = print ("  Poisson(4) quantile 0.99         = " ^ Int.toString (D.Poisson.quantile pparam 0.99) ^ "\n")
val () = print ("  Poisson(4) entropy               = " ^ fmt (D.Poisson.entropy pparam) ^ "\n")

val () = print "\nSampling:\n"
val (rolls, rngB1) = D.DiscreteUniform.sampleN { lo = 1, hi = 6 } 10 rngB
val () = print ("  ten dice                  = " ^ ints rolls ^ "\n")
(* one uniform or two per draw, where Binomial.sample would use a million *)
val (heads, rngB2) = D.Binomial.sampleFastN { n = 1000000, p = 0.5 } 3 rngB1
val () = print ("  Binomial(1e6,0.5) x 3     = " ^ ints heads ^ "\n")
(* an alias table is built once; each draw after that is O(1) *)
val table = D.Categorical.prepare (Vector.fromList [1.0, 2.0, 3.0, 4.0])
val (picks, rngB3) = D.Categorical.sampleWithN table 12 rngB2
val () = print ("  Categorical(1,2,3,4) x 12 = " ^ ints picks ^ "\n")
val (ts, _) = D.StudentT.sampleN { df = 5.0 } 3 rngB3
val () = print ("  StudentT(5) x 3           = " ^ String.concatWith " " (List.map fmt ts) ^ "\n")
