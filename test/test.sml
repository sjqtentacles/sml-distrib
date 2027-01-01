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

    (* ---- regressions: tails, large parameters, sampler distributions ---- *)
    fun relClose name (expected, actual) =
      check name (Real.abs (actual / expected - 1.0) <= 1E~11)
    fun moments n sampler =
      let
        fun loop (0, sx, sxx, _) =
              let val m = sx / real n in (m, sxx / real n - m * m) end
          | loop (i, sx, sxx, s) =
              let val (x, s') = sampler s
              in loop (i - 1, sx + x, sxx + x * x, s') end
      in loop (n, 0.0, 0.0, s0) end
    fun checkMoments name n sampler (mean, var, tolM, tolV) =
      let val (m, v) = moments n sampler
      in
        check (name ^ " mean") (Real.abs (m - mean) <= tolM);
        check (name ^ " variance") (Real.abs (v - var) <= tolV)
      end
    fun count n sampler pred =
      let
        fun loop (0, c, _) = c
          | loop (i, c, s) =
              let val (x, s') = sampler s
              in loop (i - 1, if pred x then c + 1 else c, s') end
      in loop (n, 0, s0) end
    fun checkDomain name thunk =
      check name ((ignore (thunk ()); false) handle D.Domain _ => true)
    val nan = Real.posInf - Real.posInf

    val () = section "Normal cdf at full precision"
    val () = List.app
      (fn (z, name, e) => relClose ("N(0,1) cdf(" ^ name ^ ")")
                                   (e, D.Normal.cdf std z))
      [ (~20.0, "-20", 2.753624118606e~89), (~9.0, "-9", 1.128588405954e~19),
        (~5.0, "-5", 2.866515718792e~7), (~3.0, "-3", 1.349898031630e~3),
        (~1.0, "-1", 1.586552539315e~1), (3.0, "3", 9.986501019684e~1) ]
    val () = check "N(0,1) cdf(0) is exactly 0.5"
                   (Real.== (D.Normal.cdf std 0.0, 0.5))
    val () = check "N(0,1) cdf(+-inf)"
                   (Real.== (D.Normal.cdf std Real.posInf, 1.0) andalso
                    Real.== (D.Normal.cdf std Real.negInf, 0.0))

    val () = section "Gamma at infinity, and cdfs with large parameters"
    val () = List.app
      (fn (name, shape) =>
         let val p : D.Gamma.param = { shape = shape, scale = 1.0 }
         in check ("Gamma(" ^ name ^ ",1) pdf(+inf) is 0")
                  (Real.== (D.Gamma.pdf p Real.posInf, 0.0));
            check ("Gamma(" ^ name ^ ",1) cdf(+inf) is 1")
                  (Real.== (D.Gamma.cdf p Real.posInf, 1.0))
         end)
      [("0.5", 0.5), ("1", 1.0), ("2", 2.0)]
    (* P(a, a) = 1/2 + 1/(3 sqrt (2 pi a)) + O(a^(-3/2)) *)
    val () = checkRealTol 1E~8 "Gamma(1e6,1) cdf(1e6)"
               (0.5 + 1.0 / (3.0 * Math.sqrt (2.0 * Math.pi * 1E6)),
                D.Gamma.cdf { shape = 1E6, scale = 1.0 } 1E6)
    val () = checkRealTol 1E~7 "Beta(1e7,1e7) cdf(0.5)"
               (0.5, D.Beta.cdf { alpha = 1E7, beta = 1E7 } 0.5)

    val () = section "Binomial with large n"
    val b2000 : D.Binomial.param = { n = 2000, p = 0.5 }
    val () = checkReal "Binom(2000,0.5) pdf(1000)"
                       (0.01783901114585, D.Binomial.pdf b2000 1000)
    val () = checkReal "Binom(2000,0.5) cdf(1000)"
                       (0.50891950557286, D.Binomial.cdf b2000 1000)
    val () = checkReal "Binom(50,0.3) cdf(20)"
                       (0.95223616457947, D.Binomial.cdf { n = 50, p = 0.3 } 20)
    val () = check "Binom cdf(n) is exactly 1"
                   (Real.== (D.Binomial.cdf { n = 50, p = 0.1 } 50, 1.0))
    (* 100 | 101 is where pdf switches from the product to logs *)
    fun pdfSum n =
      List.foldl (fn (k, a) => a + D.Binomial.pdf { n = n, p = 0.3 } k) 0.0
                 (List.tabulate (n + 1, fn k => k))
    val () = checkReal "Binom(100) pdf sums to 1" (1.0, pdfSum 100)
    val () = checkReal "Binom(101) pdf sums to 1" (1.0, pdfSum 101)
    val () = checkReal "Binom(2000,0) pdf(0)" (1.0, D.Binomial.pdf { n = 2000, p = 0.0 } 0)
    val () = checkReal "Binom(2000,0) pdf(1)" (0.0, D.Binomial.pdf { n = 2000, p = 0.0 } 1)
    val () = checkReal "Binom(2000,1) pdf(n)" (1.0, D.Binomial.pdf { n = 2000, p = 1.0 } 2000)
    val () = checkReal "Binom(5,0) cdf(0)" (1.0, D.Binomial.cdf { n = 5, p = 0.0 } 0)
    val () = checkReal "Binom(5,1) cdf(4)" (0.0, D.Binomial.cdf { n = 5, p = 1.0 } 4)

    val () = section "Poisson pdf/cdf edge cases"
    val () = checkReal "Poisson(0) pdf(0)" (1.0, D.Poisson.pdf { lambda = 0.0 } 0)
    val () = checkReal "Poisson(0) pdf(1)" (0.0, D.Poisson.pdf { lambda = 0.0 } 1)
    val () = checkReal "Poisson(0) cdf(0)" (1.0, D.Poisson.cdf { lambda = 0.0 } 0)
    val () = checkReal "Poisson(3) cdf(1)" (4.0 * em3, D.Poisson.cdf p3 1)
    val () = checkReal "Poisson(50) cdf(45)"
                       (0.26686647405964, D.Poisson.cdf { lambda = 50.0 } 45)
    val () = check "Poisson cdf never exceeds 1"
                   (D.Poisson.cdf { lambda = 50.0 } 400 <= 1.0)
    val () = checkReal "Poisson cdf at the largest 32-bit k"
                       (1.0, D.Poisson.cdf p3 2147483647)

    val () = section "NaN arguments and small exact cases"
    val () = check "Normal cdf(nan) is nan" (Real.isNan (D.Normal.cdf std nan))
    val () = check "Gamma cdf(nan) is nan" (Real.isNan (D.Gamma.cdf g2 nan))
    val () = check "Beta cdf(nan) is nan" (Real.isNan (D.Beta.cdf b05 nan))
    val () = check "Binom(1,0.5) cdf(0) is exactly 0.5"
                   (Real.== (D.Binomial.cdf { n = 1, p = 0.5 } 0, 0.5))
    val () = check "Binom(10,0.5) cdf(4) is exactly 386/1024"
                   (Real.== (D.Binomial.cdf b10 4, 386.0 / 1024.0))
    val () = check "Poisson(1) cdf(1) = pdf(0) + pdf(1)"
                   (Real.== (D.Poisson.cdf { lambda = 1.0 } 1,
                             D.Poisson.pdf { lambda = 1.0 } 0 + D.Poisson.pdf { lambda = 1.0 } 1))
    (* the summed and the closed form agree across each switch *)
    fun step cdf pdf k = cdf k - cdf (k - 1) - pdf k
    val () = List.app
      (fn n => checkReal ("Binom(" ^ Int.toString n ^ ") cdf steps by pdf")
                 (0.0, step (D.Binomial.cdf { n = n, p = 0.3 }) (D.Binomial.pdf { n = n, p = 0.3 }) 30))
      [100, 101]
    val () = List.app
      (fn (l, name) => checkReal ("Poisson(" ^ name ^ ") cdf steps by pdf")
                 (0.0, step (D.Poisson.cdf { lambda = l }) (D.Poisson.pdf { lambda = l }) 100))
      [(100.0, "100"), (100.5, "100.5")]
    val () = check "Binomial cdf never exceeds 1"
                   (List.all (fn k => D.Binomial.cdf { n = 50, p = 0.1 } k <= 1.0)
                             (List.tabulate (51, fn k => k)))

    val () = section "Gamma sample distribution"
    val () = checkMoments "Gamma(1,1)" 50000 (D.Gamma.sample g1) (1.0, 1.0, 0.02, 0.05)
    val low = count 50000 (D.Gamma.sample g1) (fn x => x < 0.01)
    (* P(X < 0.01) = 0.00995: 498 expected, standard deviation 22 *)
    val () = check "Gamma(1,1) lower tail frequency" (low > 400 andalso low < 600)
    val () = checkMoments "Gamma(0.5,2)" 50000 (D.Gamma.sample ghalf) (1.0, 2.0, 0.03, 0.15)

    val () = section "Beta sample distribution"
    val () = checkMoments "Beta(2,3)" 50000 (D.Beta.sample { alpha = 2.0, beta = 3.0 })
                          (0.4, 0.04, 0.004, 0.001)
    val () = checkInt "Beta(0.001,0.001) draws outside [0,1]"
      (0, count 5000 (D.Beta.sample { alpha = 0.001, beta = 0.001 })
                (fn x => not (x >= 0.0 andalso x <= 1.0)))

    val () = section "Poisson sample distribution"
    fun poisson lambda s =
      let val (k, s') = D.Poisson.sample { lambda = lambda } s in (real k, s') end
    (* tolerances are about 4 standard errors; 500 is where the method changes *)
    val () = List.app
      (fn (lambda, name) =>
         checkMoments ("Poisson(" ^ name ^ ")") 4000 (poisson lambda)
           (lambda, lambda, 4.0 * Math.sqrt (lambda / 4000.0), 0.1 * lambda))
      [ (10.0, "10"), (499.0, "499"), (500.0, "500"), (1000.0, "1000"),
        (1000000.0, "1000000") ]
    val () = checkInt "Poisson(0) sample" (0, #1 (D.Poisson.sample { lambda = 0.0 } s0))

    val () = checkDomain "Poisson(3e9) sample"
                         (fn () => D.Poisson.sample { lambda = 3E9 } s0)
    val () = check "Poisson(2e9) sample"
                   (Real.abs (real (#1 (D.Poisson.sample { lambda = 2E9 } s0)) - 2E9) < 1E6)

    val () = section "invalid parameters raise Domain"
    fun badNormal name p =
      ( checkDomain ("Normal.pdf " ^ name) (fn () => D.Normal.pdf p 0.0)
      ; checkDomain ("Normal.cdf " ^ name) (fn () => D.Normal.cdf p 0.0)
      ; checkDomain ("Normal.sample " ^ name) (fn () => D.Normal.sample p s0) )
    val () = badNormal "sigma=-1" { mu = 0.0, sigma = ~1.0 }
    val () = badNormal "sigma=0" { mu = 0.0, sigma = 0.0 }
    val () = badNormal "mu=nan" { mu = nan, sigma = 1.0 }
    fun badGamma name p =
      ( checkDomain ("Gamma.pdf " ^ name) (fn () => D.Gamma.pdf p ~1.0)
      ; checkDomain ("Gamma.cdf " ^ name) (fn () => D.Gamma.cdf p ~1.0)
      ; checkDomain ("Gamma.sample " ^ name) (fn () => D.Gamma.sample p s0) )
    val () = badGamma "shape=0" { shape = 0.0, scale = 1.0 }
    val () = badGamma "shape=inf" { shape = Real.posInf, scale = 1.0 }
    val () = badGamma "scale=nan" { shape = 1.0, scale = nan }
    fun badBeta name p =
      ( checkDomain ("Beta.pdf " ^ name) (fn () => D.Beta.pdf p 2.0)
      ; checkDomain ("Beta.cdf " ^ name) (fn () => D.Beta.cdf p 2.0)
      ; checkDomain ("Beta.sample " ^ name) (fn () => D.Beta.sample p s0) )
    val () = badBeta "alpha=0" { alpha = 0.0, beta = 1.0 }
    val () = badBeta "beta=-1" { alpha = 1.0, beta = ~1.0 }
    fun badPoisson name p =
      ( checkDomain ("Poisson.pdf " ^ name) (fn () => D.Poisson.pdf p ~1)
      ; checkDomain ("Poisson.cdf " ^ name) (fn () => D.Poisson.cdf p ~1)
      ; checkDomain ("Poisson.sample " ^ name) (fn () => D.Poisson.sample p s0) )
    val () = badPoisson "lambda=-1" { lambda = ~1.0 }
    val () = badPoisson "lambda=nan" { lambda = nan }
    fun badBinomial name p =
      ( checkDomain ("Binomial.pdf " ^ name) (fn () => D.Binomial.pdf p ~1)
      ; checkDomain ("Binomial.cdf " ^ name) (fn () => D.Binomial.cdf p ~1)
      ; checkDomain ("Binomial.sample " ^ name) (fn () => D.Binomial.sample p s0) )
    val () = badBinomial "n=-1" { n = ~1, p = 0.5 }
    val () = badBinomial "p=1.5" { n = 5, p = 1.5 }
    val () = badBinomial "p=nan" { n = 5, p = nan }
    val () = ExtTests.run ()
    val () = CallerShapes.run ()
    val () = ExtTestsXoshiro.run ()
  in Harness.run () end
end
