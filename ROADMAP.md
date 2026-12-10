# Roadmap

What is still to do in StateRendering. What is built is described in the
[README](README.md); finished items are removed, and git history has them (the explorer's
phases V0–V2b were tracked in CICalc's ROADMAP until 2026-12-02).

## The explorer (GLMakie)

The explorer reads a CICalc results archive. The look tier never solves; it may
contract stored data (CICalc's rule 1): densities, natural orbitals and conditional
densities are contractions of stored CI vectors with stored orbitals (CICalc's
`orbitals: {amplitudes: true}` product).

### The design

**The idea.** The state structure is a graph. Its nodes are levels (a sector, a level,
its states), and three kinds of edge join them: radiative lines between sectors,
phonon couplings within a sector, and symmetry relations (the same level in a subgroup,
the split a field makes, a parent level). Every node already has a physical position:
its sector, its irrep and its energy. So the map is a **Grotrian diagram**, the
spectroscopist's level scheme, and needs no graph layout. Navigation is one selection
on that map, seen through a chosen **lens**, with detail panels and a 3-D window that
follow the selection.

**Two windows** (GLMakie runs several `Screen`s):

```text
MAP WINDOW ───────────────────────────────────────────────────────────────────────
 lens ▾ Recombination │ group ▾ C6v │ field ▾ none │ find ▾ "XX 3"…  ◀ ▶  history
┌ level map (Grotrian) ─────────────────────────────┬ detail (per lens) ──────────┐
│   0     e   h      X          X⁻     X⁺     XX   │ state card: E, label,       │
│        Γ9  Γ8  Γ1 Γ2 … Γ6   Γ7 Γ8 Γ9    …   Γ1 Γ5 │ closure, τ, S, dipole       │
│   ─    ─   ─   ═  ─     ═    ─  ─  ─   …   ─  ═   ├─────────────────────────────┤
│        ─       ─     ═  ═      ─       …      ─   │ lens panels (swapped by     │
│   edges of the lens: lines, couplings, splits     │ SpecApi), e.g. the emission │
│   (hover: DataInspector; click: select)           │ sticks, the line shape, the │
├ fine structure of the selected manifold (µeV) ────┤ irrep weights, the make-up  │
│   levels, the symmetric fit, the breaking residual│ heatmap                     │
└───────────────────────────────────────────────────┴─────────────────────────────┘
STATE WINDOW (3-D, follows the selection) ─────────────────────────────────────────
 mode ▾ densities │ orbitals │ natural orbitals │ constituents │ conditional
 render ▾ isosurface │ cloud (volume :absorption) │ slices      fraction ─  geometry ☐
```

**The map.**
- **Columns:** sectors in charge order (0 | e h | X | X⁻ X⁺ | XX), then one sub-column
  per irrep of the chosen group. Energies are measured from each sector's ground level,
  in meV, so sectors 3 eV apart share one axis.
- **Nodes:** a short level line, coloured by irrep, with the degeneracy on hover.
  Hollow when the level is unclosed, red-ringed when the measured label disagrees with
  a declared one.
- **Fine structure:** meV hides µeV splittings, so a second axis shows the selected
  manifold in µeV, with the symmetric (A1) fit and the residual the breaking leaves.

**The lenses.** Each one chooses the edges, how the nodes are drawn, and the detail panels.

| lens | nodes | edges | detail panels | data |
|---|---|---|---|---|
| Recombination | width ∝ log total rate, colour = axial share | radiative lines, width ∝ log rate, colour = polarisation; selecting a node lights its decay tree and its feeders, with yields | emission sticks from the level; lifetimes and branching ratios; the cascade around it | stored (rates, cascade) |
| Phonons | halo ∝ Huang–Rhys S, E_pol on hover | LO couplings λ_αn within a sector; red where E_n − E_α ≈ ħω (a resonance flag) | the T = 0 line shape; the coupling's channel weights | S, E_pol, one line shape and the channel summary are stored; λ_αn and the flags need CICalc's polaron product |
| Symmetry | irrep colour, closure, disagreement | the group menu re-columns the map by a subgroup's labels; the field menu (E or B, along or across the axis) draws which levels split | irrep weights and leakage; breaking content; the invariant fit; the allowed polarisations of each line | stored (labels, subgroups, frame); field splitting is group theory on the stored frame and content |
| Composition | colour = species λ₁ (how close to one product) | none | the make-up heatmap (X: e × h; XX: exciton pairs ⇄ e pair ⊗ h pair; trions: pair ⊗ spectator); a cell click drives the 3-D window | stored vectors (`keep:`) |
| CI | colour = the Coulomb part of the energy (blue lowers it, red raises it; grey where not stored) | none | the CI matrix by term between the strongest determinants (`plot_ci_terms`): what each element adds to the line's states, and their energy by term over the whole basis | stored (`compute: terms`) |

**The 3-D window.**
- **Modes:** stored densities; orbitals; natural orbitals with a λ slider; constituents,
  the two excitons of a clicked XX cell; conditional densities, given an anchor point.
- **Rendering:** isosurfaces enclosing a fraction of each particle; `volume` with
  `:absorption` for diffuse states, with no threshold to choose; `volumeslices` for
  2-D cuts.
- **Picking the anchor:** click a slice (`position_on_plot` on the heatmap) and the
  conditional density updates.
- Order-independent transparency (`oit = true`) for overlapping e and h surfaces.
- Isosurface meshes cached per (state, mode, fraction).

**Interaction, and the Makie mechanism for each.**

| action | mechanism |
|---|---|
| click a level, line or cell | `pick` / `onpick` on the level, edge and heatmap plots, index → node or edge id |
| hover for details | `DataInspector`, with an `inspector_label` per plot |
| keys: ↑↓ along a column, ←→ across irreps, PgUp/PgDn across sectors, Enter follows the strongest line, Backspace goes back, 1–4 switch lens (5 for Phonons) | `events(fig).keyboardbutton` |
| find a level by name ("XX 3", "Γ6") | the searchable `Menu` |
| swap the detail panels with the lens | `SpecApi` (`GridLayoutSpec` in an Observable) |
| zoom one sector's column | Axis interactions, plus a scroll handler per column (`register_interaction!`) |
| pin a note on a level | `TextLabel` / `Tooltip` |
| export what is on screen | a button that renders the static `plot_*` of the selection with CairoMakie into `RUN_figures/explorer/` |

**Architecture.**
- **The model, no Makie:** an `ExplorerModel` built from the archive. It holds the
  nodes, the edge lists per lens with their attributes, the selection and history as
  Observables, and lazy, cached reads of heavy data (`HeavyRef`). It is tested
  without a backend.
- **The views:** `draw_*!(pos, model)` functions. Each static `plot_*` is a Figure
  plus one `draw_*!`, so the static figures and the explorer share one drawing path.
- **The backends:** GLMakie for interaction, CairoMakie for the tests and for export.

### Open work

- [ ] **V1:** a manual check under GLMakie: picking, hover, keys, menus, the second
  window.
- **V3, correlation.**
  - [ ] Conditional densities between e and h, and within one species: XX1's second
    hole given the first shows the H1/H4 avoidance.
  - [ ] The trion pair in Löwdin–Shull form.
- **V4, comparison.**
  - [ ] Two archives side by side (raw against projected, or two geometries), with the
    selection synced by label.
  - [ ] A sweep slider through a series of archives, levels tracked by the sweep rule.
- **V5, phonons,** once CICalc's polaron product and acoustic couplings are in.
  - [ ] The Phonons lens; its edges are the polaron product's λ_αn and resonance flags.
- **Recombination.**
  - [ ] A view that plays the populations of CICalc's planned `recombination:` product on
    the Grotrian map.

**Tests still to write.**
- Field splittings in the Symmetry lens against CICalc's `field_degeneracies`.
- A conditional density integrates to 1 (V3).
- The manual GLMakie checklist: picking, hover, keys, menus, the second window.
