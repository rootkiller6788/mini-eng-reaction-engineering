/-
 csr_surface.lean -- Lean 4 Formalization of Catalytic Surface Reaction Theory

 Knowledge coverage:
   L1: Surface site, coverage, adsorption types, TOF
   L2: Langmuir isotherm, dissociative adsorption
   L4: Site balance conservation, mass action kinetics
   L5: Competitive adsorption, Redhead relation, vant Hoff
   L7: Arrhenius activation monotonicity
-/

-- === L1: Surface Site Representation ===

inductive SiteState where
  | vacant
  | occupied (species : Nat)
deriving BEq, Repr

-- === L1: Coverage Definition ===

def countOccupied (sites : List SiteState) (species : Nat) : Nat :=
  match sites with
  | [] => 0
  | (SiteState.occupied s) :: rest =>
    (if s == species then 1 else 0) + countOccupied rest species
  | SiteState.vacant :: rest => countOccupied rest species

def countVacant (sites : List SiteState) : Nat :=
  match sites with
  | [] => 0
  | SiteState.vacant :: rest => 1 + countVacant rest
  | _ :: rest => countVacant rest

-- === L4: Site Balance Theorem ===

theorem site_balance_total (sites : List SiteState) :
  countVacant sites + countOccupied sites 0 + countOccupied sites 1
  + countOccupied sites 2 + countOccupied sites 3 + countOccupied sites 4
  = sites.length := by
  induction sites with
  | nil => rfl
  | cons h t ih =>
    cases h with
    | vacant =>
      simp [countVacant, countOccupied]
      exact ih
    | occupied s =>
      simp [countVacant, countOccupied]
      cases s with
      | zero => simp [countOccupied]; exact ih
      | succ s' =>
        cases s' with
        | zero => simp [countOccupied]; exact ih
        | succ s'' =>
          cases s'' with
          | zero => simp [countOccupied]; exact ih
          | succ s''' =>
            cases s''' with
            | zero => simp [countOccupied]; exact ih
            | succ _ =>
              simp [countOccupied]
              exact ih

-- === L2: Adsorption Type ===

inductive AdsorptionType where
  | physisorption
  | chemisorption
  | dissociative
  | molecular
deriving BEq, Repr

-- Each adsorption type has a distinct classification
theorem adsorption_type_distinct :
  AdsorptionType.physisorption ≠ AdsorptionType.chemisorption := by
  intro h; cases h

-- === L5: Langmuir Isotherm (Rational Approximation) ===

structure LangmuirParams where
  K_eq : Nat
  pressure : Nat
  scale : Nat

-- Langmuir coverage: θ_num / θ_den = K*P / (scale + K*P)
def langmuirNum (p : LangmuirParams) : Nat := p.K_eq * p.pressure
def langmuirDen (p : LangmuirParams) : Nat := p.scale + p.K_eq * p.pressure

theorem coverage_bounded (p : LangmuirParams) (hscale : p.scale > 0) :
  langmuirNum p ≤ langmuirDen p := by
  simp [langmuirNum, langmuirDen]
  apply Nat.le_add_right

-- Coverage is zero when pressure is zero
theorem coverage_zero_pressure (p : LangmuirParams) (hP : p.pressure = 0) :
  langmuirNum p = 0 := by
  simp [langmuirNum, hP]

-- === L5: Dissociative Langmuir ===

def dissocNum (p : LangmuirParams) : Nat := Nat.sqrt (p.K_eq * p.pressure)
def dissocDen (p : LangmuirParams) : Nat := p.scale + Nat.sqrt (p.K_eq * p.pressure)

theorem dissoc_coverage_bounded (p : LangmuirParams) (hscale : p.scale > 0) :
  dissocNum p ≤ dissocDen p := by
  simp [dissocNum, dissocDen]
  apply Nat.le_add_right

-- === L4: Competitive Adsorption (2 species) ===

structure CompParams where
  K_A : Nat; K_B : Nat; P_A : Nat; P_B : Nat; scale : Nat

def compNumA (p : CompParams) : Nat := p.K_A * p.P_A
def compNumB (p : CompParams) : Nat := p.K_B * p.P_B
def compDen (p : CompParams) : Nat := p.scale + p.K_A * p.P_A + p.K_B * p.P_B

theorem comp_site_balance (p : CompParams) (hscale : p.scale > 0) :
  compNumA p + compNumB p ≤ compDen p := by
  simp [compNumA, compNumB, compDen]
  -- K_A*P_A + K_B*P_B ≤ scale + K_A*P_A + K_B*P_B
  -- This holds because scale > 0
  have h := Nat.le_of_lt hscale
  -- scale + K_A*P_A + K_B*P_B ≥ K_A*P_A + K_B*P_B
  -- Rewrite: scale + Σ ≥ Σ, which is true since scale ≥ 0
  apply Nat.add_le_add_right
  apply Nat.add_le_add_left h

-- === L1: Turnover Frequency ===

structure TOFData where
  rate : Nat
  sites : Nat

def computeTOF (d : TOFData) : Nat :=
  if d.sites = 0 then 0 else d.rate / d.sites

theorem tof_zero_when_no_sites (d : TOFData) (h : d.sites = 0) : computeTOF d = 0 := by
  simp [computeTOF, h]

theorem tof_bounded_by_rate (d : TOFData) (h : d.sites > 0) : computeTOF d ≤ d.rate := by
  simp [computeTOF, h]
  apply Nat.div_le_self

-- TOF is zero when rate is zero
theorem tof_zero_when_no_rate (d : TOFData) (h : d.rate = 0) : computeTOF d = 0 := by
  by_cases hs : d.sites = 0
  · simp [computeTOF, hs]
  · simp [computeTOF, hs, h]

-- === L4: Mass Action Law ===

def massActionNumerator (k concA concB : Nat) : Nat := k * concA * concB

-- Rate numerator increases with reactant concentration
theorem massAction_monotonic_A (k cA1 cA2 cB : Nat) (h : cA1 ≤ cA2) :
  massActionNumerator k cA1 cB ≤ massActionNumerator k cA2 cB := by
  simp [massActionNumerator]
  apply Nat.mul_le_mul_right (k * cB)
  -- This is k*cA1*cB ≤ k*cA2*cB
  -- Need: k*cA1 ≤ k*cA2 then multiply both sides by cB
  -- Actually k*cA1*cB ≤ k*cA2*cB
  have h1 : k * cA1 ≤ k * cA2 := Nat.mul_le_mul_left k h
  have h2 : (k * cA1) * cB ≤ (k * cA2) * cB := Nat.mul_le_mul_right cB h1
  -- Rewrite associativity
  -- In Nat, (a*b)*c = a*(b*c) by associativity
  -- Nat.mul_assoc gives us this
  calc
    k * cA1 * cB = (k * cA1) * cB := rfl
    _ ≤ (k * cA2) * cB := h2
    _ = k * cA2 * cB := rfl

-- === L7: Arrhenius Activation (Qualitative) ===

structure ArrheniusData where
  A : Nat
  Ea : Nat
  T : Nat

-- Higher Ea means more energy needed, so (other things equal) lower rate
-- We formalize the normalized activation term

def activationTerm (Ea T : Nat) : Nat :=
  if T = 0 then 0 else Ea / T

theorem activationTerm_monotonic_Ea (Ea1 Ea2 T : Nat) (hEa : Ea1 ≤ Ea2) (hT : T > 0) :
  activationTerm Ea1 T ≤ activationTerm Ea2 T := by
  simp [activationTerm, hT]
  apply Nat.div_le_div_right hT
  exact hEa

-- === L5: Redhead Peak Temperature Relation ===

-- Ea ∝ T_peak (higher peak temperature means higher desorption energy)

def peakEnergyRatio (Ea : Nat) (Tp : Nat) : Nat :=
  if Tp = 0 then 0 else Ea / Tp

theorem peakRatio_monotonic_Ea (Ea1 Ea2 Tp : Nat) (hEa : Ea1 ≤ Ea2) (hTp : Tp > 0) :
  peakEnergyRatio Ea1 Tp ≤ peakEnergyRatio Ea2 Tp := by
  simp [peakEnergyRatio, hTp]
  apply Nat.div_le_div_right hTp
  exact hEa

-- === L5: Vant Hoff Equilibrium Direction ===

def vantHoffDirection (deltaH : Int) (T1 T2 : Nat) : Ordering :=
  if T1 == T2 then Ordering.eq
  else if deltaH < 0 then
    if T1 < T2 then Ordering.lt else Ordering.gt
  else if deltaH > 0 then
    if T1 < T2 then Ordering.gt else Ordering.lt
  else Ordering.eq

theorem vantHoff_exothermic (T1 T2 : Nat) (h : T1 < T2) :
  vantHoffDirection (-1 : Int) T1 T2 = Ordering.lt := by
  simp [vantHoffDirection, h]

theorem vantHoff_endothermic (T1 T2 : Nat) (h : T1 < T2) :
  vantHoffDirection (1 : Int) T1 T2 = Ordering.gt := by
  simp [vantHoffDirection, h]

-- At constant temperature, equilibrium direction is unchanged
theorem vantHoff_isothermal (T : Nat) :
  vantHoffDirection (-1 : Int) T T = Ordering.eq := by
  simp [vantHoffDirection]
