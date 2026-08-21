# Experiments you can actually run without a lab

Part of the Open Amb a 1 project: <https://github.com/rvs-research/ambrosia-open>  
Contact: rvs.research@protonmail.com

The four target patches in this repo are a prediction. Turning a prediction into something a company
will act on takes wet-lab data — but far less of it, and far cheaper, than most people assume.

This document is written for one specific person: someone who is allergic to ragweed, has no
institutional affiliation, no fume hood, and a few thousand dollars at most. Everything below is
legal in-vitro work on your own biological material. Costs are order-of-magnitude, in USD.

---

## Absolute limits — read first

- **Never inject anything into yourself.** Not purified allergen, not a designed protein, not
  anything from this repo. Allergen injection outside a clinic causes anaphylaxis; designed proteins
  have unknown immunogenicity. There is no version of this project where self-injection is the next
  step, and any result obtained that way would be worthless as evidence anyway.
- **No home skin-prick testing.** Same reason.
- **Handle only your own blood**, and only after it has been drawn by a clinical lab.
- **Do not buy raw ragweed pollen.** You are allergic to it. Buy purified protein instead — it is
  safer, cleaner, and it is what the assay actually needs.

---

## Tier 0 — one blood test. ~$40–100. Do this before anything else.

Order a **component-resolved** IgE test that reports **Amb a 1 specifically** — not "ragweed extract".
ImmunoCAP codes the Amb a 1 component as **w230**; multiplex panels (ALEX2, ISAC) include it too. Any
commercial lab that offers allergy components can run it.

You get back a number in kUA/L. It decides everything downstream:

| Your Amb a 1 sIgE | What it means for this project |
|---|---|
| < 0.7 | Your serum is not a useful reagent. Stop here — the rest of the plan needs a different donor. |
| 0.7 – 3.5 | Usable but weak; assays will be noisy. |
| 3.5 – 17 | Good. Standard working range for inhibition assays. |
| > 17 | Excellent. Your serum is a genuinely valuable reagent that labs would want. |

This test also tells you whether your ragweed allergy is Amb a 1-driven at all, or whether you are
reacting mainly to profilin (Amb a 8) or polcalcin (Amb a 9/10) — in which case an Amb a 1 blocker
would not help *you*, however well it works for the population. That is worth knowing about yourself
before spending a year on it.

**Deliverable:** one number, posted publicly. Sounds trivial; component-resolved profiles from
non-clinical-trial individuals are rarely published with the donor's consent attached.

---

## Tier 0.5 — bank your serum. ~$20. Do it whether or not you can afford anything else.

Serum is the one reagent you can produce yourself, it keeps for years, and every later experiment
needs it. Banking it costs almost nothing and nothing downstream can start without it.

1. Ask for a draw into a **plain tube or a serum separator tube** — no EDTA, no heparin. Anticoagulant
   tubes give plasma, which clots later in the well and ruins ELISA plates.
2. Let it clot upright ~30–60 min at room temperature. If the lab will spin it, ask them to; if not,
   the serum separates on standing and can be pipetted off the top. It is cloudier than a spun sample
   but it works.
3. Split into **~20 small aliquots** of 100–200 µL. This is the step people skip and regret: IgE
   tolerates storage but not repeated freeze–thaw, and one big tube means every experiment damages the
   whole stock.
4. Freeze at −20 °C. A domestic freezer is adequate for months to a couple of years.
5. Label every tube with the date and your Amb a 1 sIgE value once you have it.

**Do not buy allergen protein yet.** Serum plus allergen only reproduces what the blood test already
told you — that you have IgE to ragweed. Serum becomes valuable the moment there is a *blocker* to
test against it, and not before. Bank now, buy later.

### Warning about crude extract

What is sold cheaply is usually **whole pollen extract**, not purified Amb a 1. Extract contains every
ragweed allergen at once — Amb a 1, profilin, polcalcin, plus plant glycans that bind IgE
non-specifically. If your serum lights up on crude extract you cannot tell *which* protein it bound,
so the result cannot test anything in this repository. For that you need purified or recombinant
Amb a 1 specifically, and that is the expensive item, not the cheap one.

### Warning about handling it

Lyophilised allergen is a dry powder and you are allergic to it. Opening or shaking the vial can
aerosolise it. Add buffer slowly down the wall of the vial, never shake dry powder, do it away from
your face, keep your rescue medication within reach, and do not do it alone in the house.

## Tier 1 — build a working IgE assay. ~$600–1,200. A month of evenings.

The goal: a reproducible curve showing *your* IgE binding *purified Amb a 1*. Once you have this, you
own a reagent system that can test any blocking molecule anyone designs.

**Shopping list**

| Item | Source | ~Cost |
|---|---|---|
| Natural or recombinant Amb a 1, 100 µg | Indoor Biotechnologies (the standard supplier for allergen reagents); also Biomay | $200–400 |
| Your serum | Any clinical lab: blood draw into a serum separator tube, spun, returned to you. Aliquot into 20 tubes, freeze at −20 °C | $20 |
| Anti-human IgE–HRP conjugate | SouthernBiotech, Bio-Rad, Abcam | $150–300 |
| 96-well high-binding ELISA plates, TMB substrate, stop solution, PBS-Tween, BSA | Any lab supplier | $100 |
| Plate reader | Used single-filter 450 nm reader, second-hand | $150–500 |

**On the plate reader:** if the budget will not stretch, a flatbed scanner or a phone camera on a
copy stand plus ImageJ gives usable semi-quantitative TMB readings. Say so explicitly in any write-up —
it lowers the grade of the evidence but does not invalidate a clean dose–response curve.

**Protocol sketch** (standard indirect ELISA; write the real SOP as you go and commit it here)

1. Coat wells with Amb a 1 at 1 µg/mL in carbonate buffer, overnight, 4 °C.
2. Block with 1 % BSA/PBS-T, 1 h, room temperature.
3. Add your serum in a two-fold dilution series from 1:2 to 1:256, 2 h.
4. Wash. Add anti-IgE–HRP, 1 h.
5. Wash. TMB, 15 min, stop with H₂SO₄, read at 450 nm.

**Controls that decide whether anyone believes you** — these are not optional:
- serum from a non-allergic person (a friend, same protocol) — the negative control;
- wells coated with BSA only — non-specific binding;
- no-serum wells — conjugate background;
- every point in triplicate.

**Deliverable:** a titration curve, the raw plate readings, and the SOP. This is a methods note. It
is also the thing that makes you a credible correspondent rather than someone emailing a PDF.

---

## Tier 1.5 — prove the *mechanism* before designing anything. ~$500–900.

If the goal is to convince yourself (and a lab) that blocking IgE with an IgG is real **for your own
serum**, you do not need a designed molecule at all. That is the expensive, slow, high-failure path,
and it answers a narrower question than this one.

**Use an antibody that already exists.** Monoclonal anti-Amb a 1 antibodies are sold as ELISA-kit
components. Buy one and ask: does pre-loading Amb a 1 with a known IgG reduce how much of my IgE can
bind it?

1. Coat wells with purified Amb a 1.
2. Pre-incubate with a dilution series of the commercial anti-Amb a 1 mAb, 1 h.
3. Add your serum, then anti-human-IgE–HRP, then TMB, as in Tier 1.
4. Controls: no mAb; an irrelevant mAb at the same concentrations; BSA-coated wells; no serum.

**Reading it honestly.** Your IgE is polyclonal — it binds many epitopes at once — while one mAb
covers one. So expect *partial* inhibition, not a flat line. Partial is still proof: it shows the
mechanism operates on your serum, and the size of the drop measures how much of your IgE response
that single epitope accounts for. A large drop would itself be a notable result about epitope
dominance on Amb a 1, which is exactly the thing nobody has published.

**What it proves:** blocking works on your IgE, with real numbers, at a fraction of the cost.
**What it does not prove:** anything about K101, Face 1, or any site in this repository — the
commercial mAb binds wherever it binds, which is usually undisclosed. This validates the *approach*,
not the *target*. Those are separate questions and conflating them is the easiest mistake here.

This is the right experiment to do before spending on designed binders, and the right one to put in
front of a lab.

## Tier 2 — the experiment that matters. ~$1,500–3,500 on top.

**Question:** does a molecule designed against patch K101 stop your IgE from binding Amb a 1?

A yes here is the whole project. It is the smallest experiment that converts this repository from a
hypothesis into evidence.

**Step 1 — design binders (compute, ~$50).**
Nanobodies or de-novo minibinders against the K101 patch, using open tools: RFdiffusion for the
backbone, ProteinMPNN for sequence, AlphaFold/Boltz for in-silico filtering. Rent a GPU by the hour
(vast.ai, RunPod) rather than buying one. Keep the top 3–5 designs by predicted interface quality.
Commit every design and every score, including the failures.

**Step 2 — have them made (~$500–800 each).**
Order gene synthesis plus *E. coli* expression and purification as a package from GenScript, Twist or
Genewiz. Nanobodies and small minibinders express well in *E. coli*, which is exactly why they are
the right format for someone without a lab. Budget for at least three, because most designs fail.

**Step 3 — inhibition ELISA (uses only Tier 1 reagents).**
Coat with Amb a 1 as before. Pre-incubate each well with a dilution series of the designed binder for
1 h *before* adding your serum. Then run the rest of the Tier 1 protocol.

- Signal drops as binder concentration rises → **the binder occupies an IgE epitope.**
- Signal unchanged → that design fails, or patch K101 is not an IgE epitope for you.
- Include an irrelevant nanobody at the same concentrations as the specificity control.

**Interpretation, honestly:** one serum is n=1. A clean dose–dependent inhibition curve is a strong
screening result and a legitimate preprint; it is not clinical evidence and must never be described as
such. Its real function is to make a real lab willing to repeat it on twenty sera.

---

## Tier 3 — needs a partner. Do not attempt alone.

Basophil activation tests, mediator-release assays, sera panels from 20+ patients, animal models.
All require ethics approval and a licensed facility. This is where you hand off.

**Who to approach, in order:**
1. **Rudolf Valenta's group, Medical University of Vienna** — the world centre for molecular allergen
   engineering and recombinant hypoallergen design. If anyone has a ragweed serum bank and a reason to
   care, it is them.
2. **La Jolla Institute for Immunology (Sette lab)** — they curate IEDB and do allergen epitope work;
   the empty-database finding is directly their subject.
3. Any national allergy institute with a serum bank.
4. Companies: ALK-Abelló, Stallergenes Greer (they own ragweed immunotherapy), Regeneron (they own the
   blocking-antibody playbook).

Approach them with Tier 1 data at minimum. An email with a hypothesis gets ignored; an email with a
titration curve, an open repository and a specific, cheap, falsifiable request gets answered
surprisingly often.

---

## Free work, no reagents needed

- **Extend the natural variation set.** This repo used 19 Amb a 1 sequences from UniProt. Public SRA
  and genome assemblies for *Ambrosia artemisiifolia* — especially **European invasive populations** —
  almost certainly contain more alleles that nobody has extracted. If the K101 patch is conserved in
  North American reference plants but variable in European ones, that changes the target. This is pure
  compute and it is a real contribution.
- **Redo the surface analysis on all five isoforms.** It currently runs only on the Amb a 1.1 model;
  AlphaFold models for the other four are already downloaded and unused. A patch that is conserved in
  sequence but differently exposed in another isoform is a false positive, and nothing in this repo
  would currently catch that.
- **Crystallography bait.** Prepare and publish clean constructs and crystallisation-ready sequence
  designs for Amb a 1. Someone with a beamline may take it.
- **Pollen monitoring.** A DIY Hirst-type trap plus a $100 microscope produces local pollen counts. It
  will not lead to a drug, but for people in your city it is immediately useful, and it is the kind of
  visible work that brings collaborators.
