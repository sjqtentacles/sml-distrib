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
