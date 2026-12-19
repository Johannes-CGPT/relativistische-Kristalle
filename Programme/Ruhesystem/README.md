# RF_solver – Darwin-Modell im Ruhesystem des Bunches

Umbau des Darwin-Teils aus `../WW` (`Crys_scan.cxx`, `WW_tools.cxx`) auf das momentane Ruhesystem S'
des Bunchzentrums. Die Physik steht in `Ruhesystem-Modell/rest_frame_model.tex`, Abschnitte III–VI.

## Physik in Kürze

Einheiten: Länge k_p⁻¹, Zeit ω_p⁻¹ (Eigenzeit τ in S'), Impuls m_e c, Kopplung Λ = k_p r_e.

```
H' = Σ_i [ γ'_i + K⊥/2 (x_i² + y_i²) + K∥/2 s_i² ]
   + Σ_{i<j} Λ/2 · ( 2 − v_i·v_j − (v_i·n)(v_j·n) ) / r_ij        (Darwin, wie WW_tools::calc_H)

K⊥ = γ0(1+β0)/4      K∥ = μ/2 − a0²      μ = γ0(1 − β0 V0)      a0 = −ξ_c/2
```

Die Wechselwirkung hat dieselbe Form wie im alten Code (dort `Lambda_WW = Λ/2`). Sie wird aber in S'
ausgewertet, wo v' ≪ 1 gilt: transversal v'⊥ ≈ p⊥ ≈ ε_n/σ⊥, longitudinal v'∥ ≈ δ (Energiebreite).
Das magnetische Bubblefeld in S' ist B' = K⊥(0, y, −x) im Layout (s, x, y). Es wirkt als Lorentzkraft
−ṙ × B' und leistet keine Arbeit, H' ist also eine Erhaltungsgröße.

## Bauen

MinGW-GCC liegt in `D:\MinGW` (WinLibs, GCC 16.2, OpenMP):

```
build.bat
```

Alternativ mit CMake (`CMakeLists.txt`). Es gibt keine Abhängigkeit von Blitz++ mehr.

## Aufruf

```
RF_solver.exe <ini-Datei>
```

Die ini-Datei hat das Format `schluessel = wert`, Kommentare beginnen mit `#`. Unbekannte Schlüssel werden mit einer Warnung gemeldet.

| Schlüssel | Standard | Bedeutung |
|---|---|---|
| `lambda_p_um` | 100 | Plasmawellenlänge [µm] |
| `p0_MeV` / `gamma0` | 125 / – | Impuls des Bunchzentrums [MeV/c]; `gamma0 > 0` hat Vorrang |
| `gamma_b` | 0 | Bubble-Phasengeschwindigkeit: 0 → V0 = 1, < 0 → phasenstarr (V0 = β0), > 0 → Lorentzfaktor der Bubble |
| `xi_c` | 0 | Lage des Bunchzentrums in der Bubble [k_p⁻¹]; geht über a0 = −ξ_c/2 in K∥ ein (Bell-Term) |
| `dim` | 2 | 2: Scheibe (s = 0, wie PRE 2018), 3: volle 3D-Rechnung |
| `N`, `seed`, `threads` | 1000, 1, alle | Teilchenzahl, Zufallssaat, OpenMP-Threads |
| `coupling` | exact | `exact`: Λ; `darwin_lab`: Λγ0/2, reproduziert das Labormodell aus POP 2017 |
| `darwin`, `magnetic` | 1, 1 | Darwin-Terme bzw. magnetisches Bubblefeld an/aus (nur Dynamik) |
| `init_file` | – | Startzustand aus der letzten Zeile einer früheren Ausgabe (S'-Koordinaten) |
| `min_maxiter`, `min_ftol`, `min_out_every` | 200000, 1e-6, 1000 | FIRE-Minimierung; `min_maxiter = 0` überspringt sie |
| `t_end_lab`, `out_every_lab` | 0, 10 | Dynamik bis zur Laborzeit t_end [ω_p⁻¹]; 0 = keine Dynamik |
| `dt_frac` | 0.005 | Zeitschritt als Bruchteil der Betatronperiode in S' |
| `sigma_pperp`, `sigma_delta` | 0, 0 | thermische Startimpulse: p⊥ [m_e c] und relative Energiebreite δ |
| `prefix` | run | Präfix der Ausgabedateien |

## Ausgabe

Das Zeilenlayout ist dasselbe wie bei `Crys_scan`: `t H  (p_s p_x p_y s x y) × N`. Die alten Matlab-Skripte sollten die Dateien daher lesen können.

- `<prefix>_min.dat`: Minimierung (Iteration, H'₀, Orte in S')
- `<prefix>_rest.dat`: Dynamik in S' (τ, H'−N, Zustand)
- `<prefix>_lab.dat`: Dynamik im Labor zur gemeinsamen Laborzeit t = γ0τ. Hier ist ξ = ξ_c + s'/γ0 die Lage in der Bubble, und p_ξ ist der volle Laborimpuls.
- `<prefix>.log`: Parameter, Kontinuums-Vorhersagen, Gleichgewicht, Energiedrift

## Unterschiede zum alten Code

1. **Bezugssystem:** Gerechnet wird in S' statt im Laborsystem. Die Kopplung ist das exakte Λ statt des in v/c entwickelten Labor-Darwin, und die externen Felder sind die Lorentz-transformierten Bubblefelder.
2. **Statik:** FIRE statt Gradientenverfahren mit Durchmesserkriterium. Die Minimierung läuft in skalierten Einheiten r/a_s mit a_s = (Λ/K⊥)^{1/3} und konvergiert auf max|F| < `min_ftol`.
3. **Startverteilung:** Die Elektronen werden gleichverteilt im Kontinuums-Gleichgewichtsellipsoid gestartet. Dessen Achsen folgen aus den Entelektrisierungsfaktoren, die Scheibe in 2D aus R³ = 3πΛN/(4K⊥).
4. **Fehlerbehebungen:**
   - Die Kopplung der Darwin-Geschwindigkeitskorrektur an das Bubble-Magnetfeld (alte Zeile `_k(0) += SP(r_i,_k(Range(3,5)))/4`, mit laufender Summe) ist durch die Lorentzkraft mit dem vollen ṙ ersetzt.
   - H wird jetzt berechnet und ausgegeben.
5. **Ausgabe:** Zusätzlich gibt es die Rücktransformation ins Labor mit Gleichzeitigkeitskorrektur (Ereignis bei τ − β0 s').

## Tests (Ordner `tests/`)

`test_grad.cxx` vergleicht die Bewegungsgleichungen mit numerischen Ableitungen von H' (12 Teilchen, v' ≈ 0,05, 3D):

| Größe | Ergebnis |
|---|---|
| dr/dτ gegen ∂H'/∂p | 6·10⁻¹¹ |
| dp/dτ gegen −∂H'/∂r | 8·10⁻⁷ (Grenze der finiten Differenzen) |
| dH'/dτ mit Magnetfeld | 2·10⁻⁸ relativ |

Gleichgewichte (2D-Scheiben, mittlerer Nächster-Nachbar-Abstand im Labor, ohne Fit):

| ini-Datei | Vorhersage Kontinuum (Mitte–Mittel) | RF_solver | publiziert |
|---|---|---|---|
| `paar_2d` (N = 2) | 2,268 nm = (4Λ/γ0)^{1/3} | 2,268 nm | PRE 2018 Gl. 22 |
| `paar_3d` (N = 2, phasenstarr) | 0,3627 nm = (4Λ/γ0²)^{1/3} | 0,3627 nm | LPB 2020 Gl. 13 |
| `pre2018_125MeV_N100` | 1,73–2,08 nm | 1,77 nm | ≈ 1,7 nm |
| `pre2018_125MeV_N1000` | 1,18–1,41 nm | 1,30 nm | ≈ 1,27 nm |
| `pre2018_125MeV_N4000` | 0,94–1,12 nm | 1,05 nm | ≈ 1,0 nm |
| `pre2018_25MeV_N1000` | 2,01–2,42 nm | 2,22 nm | ≈ 2,15 nm |
| `pre2018_500MeV_N1000` | 0,74–0,89 nm | 0,82 nm | ≈ 0,78 nm |
| `pop2017_exakt` (270 MeV/c, λ_p = 10,56 µm, N = 4000) | 0,16–0,19 nm | 0,18 nm | ≈ 0,18 nm (PRE 2018) |
| `pop2017_darwin_lab` (Kopplung Λγ0/2) | 1,04–1,24 nm | 1,17 nm, Durchmesser 80,9 nm | D ≈ 1,0 nm, Durchmesser 80 nm (POP 2017) |

Die publizierten Werte sind aus den Abbildungen abgelesen und daher nur ungefähr.

Dynamik (RK4, `dt_frac = 0.005`, 3 Betatronperioden):

| ini-Datei | relative Energiedrift |
|---|---|
| `dyn_2d` (N = 200, σ_p⊥ = 10⁻⁴) | 1,3·10⁻⁹ |
| `dyn_3d` (N = 60, phasenstarr, σ_p⊥ = 10⁻⁴, σ_δ = 10⁻⁵) | 7,6·10⁻¹¹ |

`dyn_3d` liegt mit N = 60 < N_c ≈ 990 im Kettenbereich, und das Gleichgewicht ist tatsächlich eine lineare Kette.

Zeiten auf diesem Rechner mit 16 Threads: N = 1000 in 2D etwa 0,6 s, N = 4000 etwa 17 s für die Minimierung.

## Grenzen

- **Adiabatik:** γ0 und ξ_c sind konstant. Beschleunigung und Dephasing (zeitabhängige K⊥, K∥, a0) sind noch nicht eingebaut.
- **Gültigkeit:** Die Rechnung gilt für v' ≪ 1 und κ = a0R' ≪ 1 (Abschnitt IV des Entwurfs), also für kalte und nicht zu lange Bunche.
- **Aufwand:** Die direkte Paarsumme kostet O(N²).
- **3D:** Für kleine K∥/K⊥ (≈ 1/γ0²) ist die Minimierung langsam (weiche longitudinale Moden). Das Ergebnis ist ein lokales Minimum, das von `seed` abhängt.
