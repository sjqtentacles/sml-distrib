(* Tests for sml-distrib. *)

structure Tests =
struct
  open Harness
  structure D = Distrib

  val std : D.Normal.param = { mu = 0.0, sigma = 1.0 }
  val invSqrt2pi = 1.0 / Math.sqrt (2.0 * Math.pi)
  val erfTol = 1E~6

  fun sampleMean n sampler seed =
    let
      fun loop (0, acc, s) = acc / real n
        | loop (i, acc, s) =
            let val (x, s') = sampler s in loop (i - 1, acc + x, s') end
    in loop (n, 0.0, seed) end

  fun run () =
  let
    val () = section "Normal pdf/cdf"
    val () = checkReal "N(0,1) pdf(0)" (invSqrt2pi, D.Normal.pdf std 0.0)
    val () = checkRealTol erfTol "N(0,1) cdf(0)=0.5" (0.5, D.Normal.cdf std 0.0)
    val () = checkRealTol erfTol "N(0,1) cdf(1)" (0.8413447460, D.Normal.cdf std 1.0)
    val () = checkRealTol erfTol "N(0,1) cdf(1.96)" (0.9750021048, D.Normal.cdf std 1.96)

    val () = section "Binomial pdf/cdf"
    val b10 : D.Binomial.param = { n = 10, p = 0.5 }
    val () = checkReal "Binom pdf(5)" (252.0 / 1024.0, D.Binomial.pdf b10 5)
    val () = checkReal "Binom cdf(10)=1" (1.0, D.Binomial.cdf b10 10)

    val () = section "Poisson pdf/cdf"
    val p3 : D.Poisson.param = { lambda = 3.0 }
    val em3 = Math.exp (~3.0)
    val () = checkReal "Poisson pdf(0)" (em3, D.Poisson.pdf p3 0)
    val () = checkReal "Poisson pdf(1)" (3.0 * em3, D.Poisson.pdf p3 1)

    val () = section "Gamma pdf"
    val g2 : D.Gamma.param = { shape = 2.0, scale = 1.0 }
    val () = checkReal "Gamma pdf at mode" (Math.exp (~1.0), D.Gamma.pdf g2 1.0)

    val () = section "Gamma cdf (regularised incomplete gamma)"
    (* Exponential(1) is Gamma(shape=1): cdf(x) = 1 - e^-x. *)
    val g1 : D.Gamma.param = { shape = 1.0, scale = 1.0 }
    val () = checkRealTol 1E~9 "Exp cdf(1) = 1-e^-1" (1.0 - Math.exp (~1.0), D.Gamma.cdf g1 1.0)
    val () = checkRealTol 1E~9 "Exp cdf(2) = 1-e^-2" (1.0 - Math.exp (~2.0), D.Gamma.cdf g1 2.0)
    (* Gamma(2,1): cdf(x) = 1 - (1+x)e^-x.  x=3 -> 1 - 4 e^-3 ~ 0.800851727. *)
    val () = checkRealTol 1E~7 "Gamma(2,1) cdf(3)" (1.0 - 4.0 * Math.exp (~3.0), D.Gamma.cdf g2 3.0)
    (* Large x must approach 1 (the old leading-term stub blew past 1 here). *)
    val () = checkRealTol 1E~6 "Gamma(2,1) cdf(20) ~ 1" (1.0, D.Gamma.cdf g2 20.0)
    val () = check "Gamma cdf monotone" (D.Gamma.cdf g2 1.0 < D.Gamma.cdf g2 2.0)

    val () = section "Gamma sample shape<1 (boost path)"
    val ghalf : D.Gamma.param = { shape = 0.5, scale = 2.0 }
    val gseed = SplitMix64.seed (Word64.fromInt 7)
    (* mean of Gamma(0.5,2) = shape*scale = 1.0; must be finite + ~1 *)
    val () = check "Gamma(0.5,2) sample mean ~1"
                 (Real.abs (sampleMean 4000 (fn s => D.Gamma.sample ghalf s) gseed - 1.0) < 0.2)

    val () = section "Beta pdf/cdf"
    val b05 : D.Beta.param = { alpha = 0.5, beta = 0.5 }
    val () = checkReal "Beta pdf(0.5) symmetric" (D.Beta.pdf b05 0.25, D.Beta.pdf b05 0.75)
    val () = checkRealTol 1E~4 "Beta cdf(0.5) ~ 0.5" (0.5, D.Beta.cdf b05 0.5)

    val () = section "sampling determinism"
    val s0 = SplitMix64.seed (Word64.fromInt 42)
    val () = checkReal "Normal sample deterministic"
                 (let val (x, _) = D.Normal.sample std s0
                      val (y, _) = D.Normal.sample std s0
                  in (x, y) end)

    val () = section "sample mean convergence"
    val () = check "Normal sample mean near 0"
                 (Real.abs (sampleMean 5000 (fn s => let val (x,s') = D.Normal.sample std s in (x,s') end) s0) < 0.15)
    val () = check "Binomial sample mean near np"
                 (Real.abs (sampleMean 3000 (fn s => let val (k,s') = D.Binomial.sample b10 s in (Real.fromInt k, s') end) s0 - 5.0) < 0.5)
  in Harness.run () end
end
