TABLE_P1_METHODS
| Method | Type I, no DIF, μ = 0 (n = 50–250) | Type I, no DIF, μ = 0.5 (n = 50–250) | Power, one-way 0.8, μ = 0: n = 50 / 100 / 150 / 250 |
|---|---|---|---|
| Benchmark: θ known | .048–.056 | .048–.054 | .38 / .71 / .83 / .96 |
| Benchmark: CML LRT, clean anchor | .052–.059 | .049–.055 | .34 / .64 / .80 / .94 |
| MIMIC without impact path | .046–.056 | .167–.603 | .32 / .62 / .78 / .93 |
| MIMIC, scale purification (M-SP) | .050–.059 | .053–.057 | .24 / .48 / .68 / .90 |
| Mantel–Haenszel, purified | .044–.055 | .047–.053 | .21 / .50 / .67 / .90 |
| CML LRT, purified | .046–.054 | .048–.051 | .24 / .49 / .69 / .90 |
| CML LRT, robust anchor (5 items) | .041–.051 | .034–.044 | .21 / .45 / .64 / .88 |
| CML LRT, robust anchor (3 items) | .028–.037 | .027–.033 | .18 / .38 / .55 / .81 |
| Rasch tree (gate) + anchortest | .010–.015 | .009–.013 | .12 / .44 / .66 / .91 |
| anchortest, no gate | .064–.073 | .062–.066 | .27 / .52 / .71 / .92 |
| 2PL IRT LRT, purified (mirt)† | .044–.060 | .040–.058 | .23 / .48 / .64 / .86 |
| Logistic regression, purified | .050–.058 | .081–.229 | .30 / .61 / .79 / .94 |
| BROCA-DIF (exploratory) | .052–.061 | .086–.238 | .32 / .62 / .79 / .94 |

TABLE_P1_EXTENSION
| Groups | Items | μ | CML | MH | M-SP | mirt† | LR | Tree split | Benchmark power |
|---|---|---|---|---|---|---|---|---|---|
| **Panel A: no DIF (Type I error, all 10 items)** |  |  |  |  |  |  |  |  |  |
| 150 + 150 | Rasch | 0 | .053 | .055 | .059 | .060 | .057 | .063 | – |
| 150 + 150 | Rasch | 0.5 | .051 | .048 | .053 | .047 | .140 | .047 | – |
| 150 + 150 | 2PL | 0 | .044 | .041 | .044 | .041 | .044 | .047 | – |
| 150 + 150 | 2PL | 0.5 | .060 | .052 | .050 | .044 | .149 | .090 | – |
| 250 + 50 | Rasch | 0 | .044 | .044 | .049 | .037 | .046 | .033 | – |
| 250 + 50 | Rasch | 0.5 | .053 | .053 | .057 | .050 | .093 | .043 | – |
| 250 + 50 | 2PL | 0 | .049 | .047 | .046 | .046 | .051 | .040 | – |
| 250 + 50 | 2PL | 0.5 | .054 | .049 | .048 | .050 | .095 | .067 | – |
| 400 + 100 | Rasch | 0 | .044 | .045 | .047 | .038 | .047 | .040 | – |
| 400 + 100 | Rasch | 0.5 | .057 | .054 | .055 | .056 | .143 | .063 | – |
| 400 + 100 | 2PL | 0 | .043 | .043 | .042 | .037 | .043 | .037 | – |
| 400 + 100 | 2PL | 0.5 | .068 | .050 | .054 | .068 | .161 | .110 | – |
| **Panel B: one-way DIF of 0.8 logits on i1, i5, i10 (power)** |  |  |  |  |  |  |  |  |  |
| 150 + 150 | Rasch | 0 | .687 | .672 | .679 | .643 | .791 | .883 | .800 |
| 150 + 150 | Rasch | 0.5 | .720 | .686 | .668 | .630 | .367 | .857 | .804 |
| 150 + 150 | 2PL | 0 | .676 | .673 | .674 | .657 | .798 | .880 | .786 |
| 150 + 150 | 2PL | 0.5 | .667 | .661 | .673 | .677 | .359 | .917 | .796 |
| 250 + 50 | Rasch | 0 | .422 | .398 | .410 | .400 | .509 | .560 | .529 |
| 250 + 50 | Rasch | 0.5 | .410 | .412 | .410 | .427 | .232 | .537 | .541 |
| 250 + 50 | 2PL | 0 | .371 | .348 | .390 | .360 | .496 | .523 | .518 |
| 250 + 50 | 2PL | 0.5 | .426 | .406 | .432 | .457 | .238 | .597 | .552 |
| 400 + 100 | Rasch | 0 | .673 | .659 | .660 | .630 | .789 | .870 | .794 |
| 400 + 100 | Rasch | 0.5 | .719 | .717 | .697 | .753 | .368 | .900 | .806 |
| 400 + 100 | 2PL | 0 | .708 | .704 | .708 | .677 | .821 | .897 | .807 |
| 400 + 100 | 2PL | 0.5 | .667 | .657 | .696 | .713 | .324 | .913 | .802 |

TABLE_P1_EXACT
| Quantity | Groups | μ | Exact | Simulated (MCSE)‡ | z‡ |
|---|---|---|---|---|---|
| E1: power, CML LRT with clean anchor (i1, i5, i10) | 150 + 150 | 0 | .781 | .800 (.014) | 1.4 |
| E1: power, CML LRT with clean anchor (i1, i5, i10) | 250 + 50 | 0 | .531 | .529 (.017) | −0.1 |
| E1: power, CML LRT with clean anchor (i1, i5, i10) | 400 + 100 | 0 | .803 | .794 (.014) | −0.6 |
| E1: power, θ known (i1, i5, i10) | 150 + 150 | 0 | .829 | .833 (.012) | 0.3 |
| E1: power, θ known (i1, i5, i10) | 250 + 50 | 0 | .576 | .573 (.016) | −0.2 |
| E1: power, θ known (i1, i5, i10) | 400 + 100 | 0 | .841 | .840 (.012) | −0.1 |
| E2: Type I, CML LRT with all other items as anchor (six items with a = 0.7 or 1.4) | 150 + 150 | 0 | .050 | .052 (.005) | 0.3 |
| E2: Type I, CML LRT with all other items as anchor (six items with a = 0.7 or 1.4) | 250 + 50 | 0 | .050 | .052 (.005) | 0.4 |
| E2: Type I, CML LRT with all other items as anchor (six items with a = 0.7 or 1.4) | 400 + 100 | 0 | .050 | .049 (.005) | −0.1 |
| E2: Type I, CML LRT with all other items as anchor (six items with a = 0.7 or 1.4) | 150 + 150 | 0.5 | .076 | .080 (.007) | 0.6 |
| E2: Type I, CML LRT with all other items as anchor (six items with a = 0.7 or 1.4) | 250 + 50 | 0.5 | .064 | .063 (.006) | −0.2 |
| E2: Type I, CML LRT with all other items as anchor (six items with a = 0.7 or 1.4) | 400 + 100 | 0.5 | .078 | .088 (.007) | 1.4 |
| E2: artificial DIF, CML estimate, logits (a = 1.4: i3, i6, i9) | 150 + 150 | 0.5 | −0.140 | −0.147 (.018) | −2.3 to 1.2 |
| E2: artificial DIF, CML estimate, logits (a = 1.4: i3, i6, i9) | 250 + 50 | 0.5 | −0.140 | −0.155 (.025) | −0.8 to −0.6 |
| E2: artificial DIF, CML estimate, logits (a = 1.4: i3, i6, i9) | 400 + 100 | 0.5 | −0.140 | −0.150 (.019) | −1.6 to 1.3 |
| E2: artificial DIF, CML estimate, logits (a = 0.7: i2, i4, i8) | 150 + 150 | 0.5 | +0.131 | +0.141 (.018) | −0.9 to 2.7 |
| E2: artificial DIF, CML estimate, logits (a = 0.7: i2, i4, i8) | 250 + 50 | 0.5 | +0.131 | +0.145 (.025) | −0.1 to 1.8 |
| E2: artificial DIF, CML estimate, logits (a = 0.7: i2, i4, i8) | 400 + 100 | 0.5 | +0.131 | +0.149 (.018) | 0.5 to 1.4 |
| E3: global CML LR test (df = 9), 2PL items | 150 + 150 | 0 | .050 | .047 (.012) | −0.3 |
| E3: global CML LR test (df = 9), 2PL items | 250 + 50 | 0 | .050 | .040 (.011) | −0.9 |
| E3: global CML LR test (df = 9), 2PL items | 400 + 100 | 0 | .050 | .037 (.011) | −1.2 |
| E3: global CML LR test (df = 9), 2PL items | 150 + 150 | 0.5 | .092 | .090 (.017) | −0.1 |
| E3: global CML LR test (df = 9), 2PL items | 250 + 50 | 0.5 | .072 | .067 (.014) | −0.3 |
| E3: global CML LR test (df = 9), 2PL items | 400 + 100 | 0.5 | .095 | .110 (.018) | 0.8 |

TABLE_P1_AIM4
| Method | DIF items: bias | RMSE | Coverage | Clean items: bias | RMSE | Coverage |
|---|---|---|---|---|---|---|
| **Panel A: no impact (μ = 0)** |  |  |  |  |  |  |
| Benchmark: θ known | .010 | .280 | .950 | −.007 | .272 | .943 |
| Benchmark: CML LRT, clean anchor | .018 | .301 | .951 | .001 | .298 | .945 |
| MIMIC without impact path | – | – | – | −.005 | .153 | .950 |
| MIMIC, scale purification (M-SP) | – | – | – | −.051 | .165 | .912 |
| Mantel–Haenszel, purified | −.050 | .344 | .926 | −.100 | .330 | .919 |
| CML LRT, purified | −.056 | .334 | .926 | −.095 | .321 | .917 |
| CML LRT, robust anchor (5 items) | −.097 | .329 | .936 | −.111 | .317 | .932 |
| CML LRT, robust anchor (3 items) | −.126 | .343 | .944 | −.139 | .322 | .945 |
| anchortest, no gate | −.065 | .345 | .882 | −.104 | .318 | .898 |
| 2PL IRT LRT, purified (mirt)† | −.098 | .336 | .930 | −.117 | .334 | .920 |
| Logistic regression, purified | −.063 | .286 | .929 | −.029 | .266 | .944 |
| BROCA-DIF (exploratory) | −.045 | .286 | .930 | −.030 | .275 | .939 |
| **Panel B: impact (μ = 0.5 SD)** |  |  |  |  |  |  |
| Benchmark: θ known | −.005 | .265 | .949 | −.016 | .267 | .954 |
| Benchmark: CML LRT, clean anchor | .011 | .290 | .954 | −.002 | .293 | .950 |
| MIMIC without impact path | – | – | – | −.264 | .303 | .571 |
| MIMIC, scale purification (M-SP) | – | – | – | −.048 | .162 | .923 |
| Mantel–Haenszel, purified | −.038 | .346 | .922 | −.079 | .317 | .931 |
| CML LRT, purified | −.040 | .325 | .922 | −.072 | .308 | .931 |
| CML LRT, robust anchor (5 items) | −.097 | .321 | .924 | −.106 | .311 | .935 |
| CML LRT, robust anchor (3 items) | −.127 | .335 | .929 | −.137 | .316 | .949 |
| anchortest, no gate | −.063 | .337 | .867 | −.095 | .314 | .902 |
| 2PL IRT LRT, purified (mirt)† | −.057 | .378 | .913 | −.080 | .317 | .936 |
| Logistic regression, purified | −.386 | .477 | .661 | −.362 | .453 | .720 |
| BROCA-DIF (exploratory) | −.374 | .471 | .682 | −.372 | .466 | .714 |
