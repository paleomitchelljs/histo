# Histology Measure 0.5

A browser tool for recording bone-histology section images: scale, outline, growth marks, tissue and a few
whole-bone observations. You get one JSON file per image. Images never leave your computer: the page reads a local
folder in place and uploads nothing. It is static HTML, CSS and JS, with no build step and no server.

## Quick start

The tool shows only short labels: no instructions, definitions or interpretation (a research digitizer, not a
teaching tool). This section and the glossary below are the protocol.

1. Serve the folder (`python3 -m http.server 8000 -d measure`), open http://localhost:8000 in Chrome or Edge,
   type your initials in the top bar, and **Open folder** (or **Try the demo**).
2. Work through the steps in the right-hand panel. **Next ›** or `]` moves on; the rail at the top shows what is
   done (✓), skipped (–) or not needed (faded).
   - **Image**: **View** (whole / part / close-up / unusable) and **Light**. If the folder has a photo of the same
     section in other light, choose it under **Other light** and **Align** it: click a landmark on the main image,
     the same landmark on the other image, then a second pair. **P** (or ◑) switches between the two.
   - **Scale**: **Scale bar**, click both ends, check the length (prefilled from the manifest when known). **Same as** takes the
     scale of another image in the folder: use it for panels of one figure at one magnification.
   - **Outline**: under **Outer**, trace **Periosteum** where the real outer surface survives and **Broken edge**
     where it doesn't; under **Inner**, trace **Medullary** (the marrow-cavity margin) and **Remodel front** (inner
     limit of readable primary bone) if secondary bone has wiped out the inner marks. A periosteum traced all the way
     round closes itself. **Centre**: **Auto** (the default: found from the outline), **Click**, or **None**. Mark sizes and
     numbers do not depend on it.
   - **Marks**: **Mark** (or `N`), click along it, `Enter` to jump a crack, `Esc` to finish. Marks are numbered from
     the inside out automatically. **EFS base** is the inner limit of the external fundamental system. For faint or
     broken sections switch to **Transect**, **New**: click the outer end, the inner end, then each mark where it
     crosses the line; **Done**. Traced marks and crossings share one set of numbers. Check them by eye: a wrong number is
     corrected in the line's menu (`T`), and two stretches of one mark traced as two are united there with **Join to**.
     **Total marks**: your total count, traced or not; tick **≥** if some may be hidden.
   - **Tissue**: answer the picture questions for each zone (see the glossary). **= outer** and **= inner** copy the
     neighbouring zone; **Copy to rest** fills the undescribed zones.
   - **Bone**: EFS, how far ringed (secondary) osteons reach, ICL, medullary bone, image quality.
   - **Export**: fix anything marked ✕, then **Export** and **Next image**.
3. If you can't do a step, pick a reason under **Skip** at the bottom of the card. If you can't answer a question,
   press **Unclear** and pick a reason. "Unclear" is useful data, so never guess.

Trace the full path of a mark wherever it can be followed. Where it cannot (crushed bones, fragments), a few crossings still
give its size, and a bare count is better than nothing.

Drag to pan, wheel to zoom, `0` fits, `[` `]` change step, `?` lists all shortcuts, ☀ shows contrast and brightness.
When you are not tracing, click a line to select it, drag its points to move them, and right-click a point to delete it.

### Seeing faint marks

- **Unrolled cortex** (▤ or `R`): a second view under the picture, along the bone from left to right, surface on top, marrow
  cavity below, so growth marks run nearly level. Marks, transects (one click) and crossings can be placed there; they are
  stored as ordinary image points. A whole bone gives one endless strip, a crushed or partial one a strip per traced piece
  of surface. **Outer** zooms to the outer third of the cortex, where marks crowd together; the wheel zooms anywhere, ⤢ goes
  back. **Local** evens out the contrast, but in grey: bands that differ in colour disappear.
- **Local contrast** (☀, or `C`): shows every place relative to its surroundings, in grey.

### Assist (off unless switched on, top bar)

| Button | Does |
|---|---|
| **Find** (Scale) | Jumps to the most likely scale bar; again for the next one. Check the length |
| **Draft** (Outline) | Traces the outline, and the marrow cavity if it is one clean hole, against a plain background. Stretches cut by the picture's border become broken edge. Always check it: printed letters or boxes on the bone's edge can be included |
| **Break** (Outline) | Two clicks on the periosteum turn the stretch between them into broken edge (the shorter way round) |
| **Cut** (Outline) | Two clicks remove the stretch between them, to be traced again |
| **Snap** tick box (`S`) | While tracing, follows the line or edge between two clicks and moves the clicks onto it. On transects, moves a crossing onto the line nearest to it. Untick it where it follows the wrong thing, such as a printed box |
| **Transect, New** | One click in the cortex draws the transect from edge to edge |

Snap only follows what has been clicked: it never adds or suggests a mark. The export records how many clicks of each line were
followed, placed in the unrolled view, or placed with local contrast on.

### Glossary of screen terms

| On screen | Means |
|---|---|
| Canals: None / Few / Many / Packed | How much of the bone is canals (holes and channels): almost none; a few, scattered; many, spread through it; packed, almost spongy |
| Canal pattern: Dots / Circular / Radial / Grid / Net / Mixed | What most canals look like: round dots or short ovals; long lines running around the bone; lines running outward like spokes; lines around joined by spokes; an irregular net; a mix |
| Canal halos | Do most canals have a halo of layered bone around them with no sharp outer edge (primary osteons)? |
| Ringed osteons: None / Few / Many / Most | Round osteons with a sharp outer ring that cut across the tissue around them (secondary osteons); Most = the bone is mostly made of them |
| Matrix (XPL): Grainy / One-way / Layered / Grainy + rings | Under crossed polars the bone between the canals is dark and speckled; bright with fibres running one way; fine bright and dark layers; grainy with bright rings around the canals |
| Lacunae: Plump / Flat / Both | Asked in plain light only: the osteocyte lacunae (tiny dark specks) are plump, round and pointing every way; flat and lined up in rows; or both kinds |
| Varies | The zone's tissue changes around the section |
| EFS | Just under the outer surface, several growth lines packed tightly together with few or no canals between them |
| Ringed osteons reach: Inner / Mid / Surface | How far out from the marrow cavity secondary osteons reach |
| Inner layer (ICL) | The marrow cavity is lined by a smooth band of layered bone with a sharp line on its outer side |
| Medullary bone | A separate lining of spongy, woven-looking bone inside the marrow cavity |
| Kastschenko's line (under More) | A wavy cement line where the cortex meets the inner (endosteal) bone |
| Crushed | The *cortex* has been pushed out of shape or its blocks have moved. Sizes are then added up from the pieces. Not for a bone whose marrow alone has collapsed |
| Cracks | Cracks or infill, but the cortex is still in place |

## What gets recorded, and why

The export holds what the growth model needs, including *why* something is missing:

- **Outer vs inner loss of marks** (model 38): the periosteum vs broken edge (where the outer surface is gone),
  the remodelling front and secondary-osteon extent (where inner marks are wiped out), and EFS lines that can't
  be separated (`counts.efs_lines_min`).
- **EFS three-state**: present / absent / unclear, with a reason, so "surface broken" never becomes "absent".
- **Interval counts**: traced marks, transect crossings and the student's count become `[count_lo, count_hi]` at
  import (open-ended if "at least").
- **Radii and zone widths**: traced curves (with a clicked or fitted centre) and transects, both in image pixels
  plus the scale.
- **Tissue per zone**: the raw answers (`zone.obs`) and the descriptors derived from them by `guide.js`
  (`matrix`, `vasc_density`, `vasc_orient`, `remodelling`, `prim_osteons`, `tissue`, `basis_light`,
  `rules_version`). The derived terms are not shown on screen, so they cannot steer the answers. The rules can be
  revised and re-applied without measuring again. A matrix call from plain
  light (lacuna shape) is marked `basis_light = plain_light_lacunae`.

## Odd cases

| Case | What to do |
|---|---|
| Wedge or fragment | View: *part*. Outline whatever edges are present; transects work well |
| Crushed bone, displaced blocks | View: *whole*, **Crushed**. Trace periosteum and medullary margin block by block (`Enter` between blocks); worn surface as **Broken edge**. The broken sides of blocks need not be traced. Mark each block's marks, or put a transect through it |
| Part of a ring only | Trace what is there. Missing surface is restored from the thickness of the cortex beside it |
| No scale bar, but another panel of the figure has one | **Same as** |
| Outer cortex eroded or broken | Trace it as **Broken edge**; answer EFS **Unclear** (surface broken) |
| Inner marks remodelled away | Trace the **Remodel front**; answer how far secondary osteons reach |
| Marks too faint to trace | Switch to transects; or give only **Total marks**, with **≥** |
| Close-up of tissue | View: *close-up*. Outline and marks are skipped; answer the tissue questions for the field |
| Plain and polarized photos of one section | Pick the second one under **Other light**; **Align**; it is not measured separately |
| A mark splits in two | Trace the split part as a new mark, then edit it (`T`) and set *Branch of* |
| No usable bone | View: *unusable*, with a reason, then export |

Automatic centre: the middle of the whole outline (periosteum and broken edge together) if it goes round (≥ 330°), otherwise a
circle through the periosteum if that spans at least 240°; on shorter arcs none is given, because on bones that are not round
it would be far off (26–33% of the radius at 90–120° on real outlines). The export records `centre_method` and `centre_fit`.

Closed outline: a periosteum clicked all the way round ends a click short of where it started. It is treated as
closed (for coverage, length and the centroid) when the gap is at most 12% of its length and no broken edge was
traced across the gap; the importer applies the same rule.

## More (optional) tools

Under **More**: the feature finder (canals and osteons), osteocyte lacuna counts, and ignore boxes.

### Feature finder

**Detect** marks every connected region that is darker (or brighter, or either) than the tissue around it.
Contrast is measured against the tissue within **Window px** and scaled by its local spread, so the section edge
and uneven staining matter less. **Sensitivity** sets the cut-off (default 1 local SD). Regions smaller than
**min area** are dropped. A connected network (reticular canals) larger than one tile (4 windows, at least 24
px) is cut into tiles, so each piece can be labelled. The search region is the traced Areas if there are any;
otherwise the cortex inside the periosteum (minus the medullary cavity) when both are traced most of the way
round the centre; otherwise all tissue. Ignore boxes are always left out. The slide background is the border
colour (white in plain light, black under crossed polars).

**Cartoon** (V) shows the candidates beside the image in the same view: grey = unlabelled, colours = labels,
pale colours = suggestions. Click a feature (in the cartoon, or on the image with **Label**, L) to label it, or
hover and press 1–6 (X = not a feature, U = clear). Where detection missed something, clicking empty tissue adds
a point feature. **Find similar** (F) compares each unlabelled candidate with the labelled ones on size, shape,
tone, colour, orientation relative to the centre, and the ring of tissue around it (which separates an osteon's
canal from a plain canal), and suggests the nearest label within **Match**. **Accept** (A) takes all
suggestions. Label some "not a feature" examples too: without negatives, nearly everything gets a suggestion.
Labelling is not covered by Undo; relabel instead.

The export stores the labelled features under `features.objects` (label, source: manual / similar / point,
pixel runs `[y, x0, x1, ...]`, centroid, area, shape) and the settings used. `<export>.mask.png` holds the whole
segmentation: each feature has its own value R + 256·G + 65536·B (0 = none); values listed in `objects[].mask_value`
are labelled, the rest are unlabelled candidates. It opens in Fiji or Python. **Load export** (choose the .json
and its .mask.png) reopens an export with exactly that segmentation, so a colleague can relabel features and
export again; the new file records `based_on`. `derived.features` gives counts, areas and area fractions per
label, overall and per zone (zone = nearest boundary outward from the centre).

Tested on the 18 Garros 2025 *Troodon* figures (plain light, about 8 µm per pixel). At that resolution the
canal network is picked up well; osteons are found through their canals, and their outlines are not traced.
Crossed-polar images are untested.


## Folder format

    my_batch/
      manifest.json      {"schema_version": "0.1", "batch_id": "...", "tasks": [ {...}, ... ]}
      <image files>      PNG / JPEG / WebP / TIFF (8 or 16 bits; uncompressed, LZW, Deflate or PackBits)
      exports/           created by the tool when it can write to the folder

Task fields: `figure_id`, `file` (required); `sha256`, `source_id`, `citation`, `taxon`, `specimen`, `element`,
`view`, `light`, `quality_tier`, `measurable`, `scale_value`, `caption`, `assignment` {measurer, repeat}.
Without a manifest, each image becomes a task and the identity fields can be typed in.
`python3 measure/tools/prepare_batch.py FOLDER` writes a manifest for a folder of images; it does not change the images.

Optional task fields for paired images: `companion_file`, `companion_light`.

## Export file (schema 0.5)

`<figure_id>__<measurer>__<timestamp>.json`. All coordinates are image pixels, origin top left.

- `task` (manifest row), `identity_edits`, `image` {file, sha256, sha256_matches_manifest, px size}, `measurer`,
  `repeat`, `started_at`, `exported_at`, `time_spent_s`, `rules_version`;
- `setup` {view: whole | part | detail | unusable, light: plain | xpl | lambda | fluorescence | ct | other,
  companion {file, light, sha256, transform [a, b, tx, ty] (main = [a −b; b a]·companion + t), transform_method},
  marks_mode};
- `calibration` {p1, p2, length, unit, `same_as` (figure_id of the image it was taken from), `found` (by **Find**)},
  `centre` [x, y] or null, `centre_auto`, `centre_method` clicked | fitted | null, `centre_fit` {method, arc_deg, rms_px};
- `aids` {assist, unrolled, local_contrast}: aids used on this image;
- `section` {position, plane, min_circumference}, `flags`, `scores` (each question's answer plus
  `<key>_reason` for "unclear"), `counts` {visible_marks, visible_at_least, efs_lines_min}, `steps`
  {id: {status: skipped, reason}}, `notes`, `validation_warnings`;
- `curves[]`: {id, kind, segments [[[x, y], ...], ...]}. Kinds: periosteum, broken_edge, medullary,
  remodel_front, mark, label, efs_inner, transect, count_area, ignore.
  - marks: mark_index, index_auto, index_uncertain, mark_type (LAG / annulus / uncertain), confidence 1–3,
    in_efs, branch_of;
  - labels: label_index, dye, label_date, age_days;
  - `how` {clicks, followed, unrolled, local_contrast, draft, across, snapped}: how the points were placed;
  - transects: one segment [outer end, inner end], `ends` {outer, inner}, `crossings[]` {p, t (0 at the outer
    end), kind, mark_index, index_auto}. The numbers are shared with the traced marks and the other transects;
  - boundary curves may carry `zone` (the tissue just inside): `obs` plus the derived descriptors above, `varies`,
    and `legacy` for zones described in 0.3 and not yet re-answered;
- `field`: the same block for a close-up (no zones);
- `lacunae[]`, `features` (see the feature finder), `based_on`;
- `derived` (convenience; recompute from the raw points): per-curve lengths, radii and coverage, marks with their share of
  the cortex and circumference, transect
  distances and radii, zones in radial order, outer-edge coverage, step states, lacuna counts, features.

Zone order: the medullary margin is always innermost and the outer edge (periosteum, else broken edge) always
outermost. Any two other curves are ordered where they run side by side, by which one lies further from the medullary
margin there (else from the centre, else nearer the periosteum). Curves that never run side by side are ordered by their
mean share of the cortex. That is a best guess on bones that grew lopsidedly, so check those numbers by hand. With no
margin, centre or outer edge to measure from, curves go by kind and index. The importer applies the same rule.

### Mark numbers

Traced marks and transect crossings get one set of numbers, 1 = innermost. Each transect is laid against the marks found so
far so that the order is kept and the shares of the cortex (0 = marrow margin, 1 = surface) differ least; a crossing that fits
no mark starts a new one; a crossing on a traced line favours that mark. On whole bones the shares allow for one common lean of
all marks to one side; where surface is lost, they are measured from the restored surface. On simulated sections as uneven as
real ones (`measure/tools/sim_sections.py`), with half the marks traced:

| | Intact | Broken | Crushed |
|---|---|---|---|
| Single numbers right | 87–89% | 80–83% | 82–83% |
| Whole section without an error | 61–66% | 46–47% | 51–56% |
| The same up to 0.4.1 (each transect counted for itself) | 14% | 17% | 14% |

So look the numbers over. Numbers typed by hand are kept, for that line or crossing alone.

Up to 0.4.0 curves went by their mean distance from the centre, which could misnumber partial arcs on bones that are not
round. Opening or importing an older export corrects the automatic numbers; numbers typed by hand are kept.

Exports and drafts from 0.4 open as they are (their centre is kept). Those from 0.1–0.3 migrate: their mark numbers
are kept as typed (`index_auto` false), and their zone descriptors are kept (`legacy`) until someone answers the new
questions.

## Import

    python3 measure/tools/import_exports.py <exports folder or files> [--out data_clean] [--min-coverage 180]

Writes `digitized_sections.csv`, `digitized_curves.csv`, `digitized_marks.csv`, `digitized_zones.csv`,
`digitized_transects.csv`, `digitized_lacunae.csv`, `digitized_features.csv` and `digitized_feature_zones.csv`. Everything is recomputed from
the raw points (the `derived` block is only cross-checked), lengths are in mm, and older exports are migrated. If one
measurer exported an image more than once, the latest export is kept. Problems go in `import_issues`.

New in 0.5: `digitized_marks.csv` has one row per growth mark, from every place it was seen: its share of the cortex, its
circumference (`circ_mm`), for rings the area inside it (`area_mm2`), how that was obtained, the degrees traced, the number of crossings and the depth below the surface.
Sections carry circumference, largest diameter and width at right angles to it, areas and cortical thickness. `count_lo` no
longer includes marks marked as guesses; `n_marks_linked` is the number of different marks seen.

`circ_method` (marks) and `size_method` (sections):

- *traced ring*: the mark was traced at least 330° round.
- *filled ring*: the unseen stretches keep the share of the cortex seen on either side of them.
- *restored ring*: part of the surface is lost (`outer_restored_deg`); the cortex there is taken to be as thick as beside the gap.
- *pieces* (crushed): lengths of the blocks' edges added up; a mark's share is applied to them. Bone that is gone is not added,
  so the sum is a minimum when blocks are missing.

**Published sizes.** Put a `published_sizes.csv` in or beside the exports folder (or name one with `--published`): `figure_id`, any of
`circ_mm`, `area_mm2`, `diam_max_mm`, `diam_min_mm`, and `source`. The people measuring never see it. Sections then get:

- `size_ratio`: digitized over published size, as a ratio of lengths;
- `flag_size_mismatch`: off by more than `--size-tolerance` (default 0.1). If all published measures agree with each other, the scale bar is
  suspect and `import_issues` says which scale would fit; otherwise it lists each measure, as one of them may be a misprint;
- `px_per_mm_published`: the scale that the published size implies, also for figures without a scale bar.

Error of a mark's circumference on simulated bones, median / worst tenth:

| Seen of the mark | Intact | Broken | Crushed |
|---|---|---|---|
| 40–80° traced | 1.3 / 6% | 3.8 / 11% | 2.1 / 10% |
| 3 crossings | 0.5 / 2% | 2.4 / 7% | 0.8 / 3% |
| Outer circumference of the bone | 0.1 / 0.2% | 3.3 / 10% | 1.0 / 4% |

New in 0.4: sections carry `view`, `light`, the other-light image, `centre_method`, `count_lo` / `count_hi`,
`efs_lines_min`, `periosteum_cov_deg`, `broken_edge_cov_deg`, `outer_broken_share`, `has_remodel_front`,
`score_*_reason` and `steps_skipped`. Zones carry `obs_*` and the derived descriptors. `digitized_transects.csv` has
one row per transect point (outer end, crossings, inner end) with the shared mark number, distance from the outer end, radius
from the centre and width to the next point inward (`n_from_inner` counts the crossings of that transect alone).

`outer_broken_share` is the share of the outer edge that is lost, by angle. For a whole section it is the share of the
circle without periosteum, measured from the centre or, if there is none, from the middle of a circle fitted to the whole
outline. For a fragment it compares the angles covered by broken edge and by periosteum, which is rough: the broken
sides of a fragment count as loss. A fragment with both edges but no centre gets no value.

The table of curves keeps two older circumference estimates, which need a centre. For marks, use `digitized_marks.csv` instead:

- `circ_polar_mm`: the radius is binned in 5° steps from the centre, gaps are interpolated around the circle,
  and the perimeter is measured. It is given only when the curve covers at least `--min-coverage` degrees.
  Error is 0.2% on complete synthetic rings.
- `circ_peri_scaled_mm`: the periosteum's perimeter multiplied by the mean ratio of the curve's radius to the
  periosteum's radius over the bins the curve covers. It is given only when the periosteum covers at least
  330°. It is meant for partly preserved inner marks. It is biased upward by centre drift, because inner
  marks are off-centre relative to the periosteum: on the drifting fixture (76 px of drift on a 460 px
  radius), a mark traced over 150° comes out 0.1–7.6% too large, worst for the innermost mark. Ratios of
  arc length do no better. Treat partial-arc circumferences as noisier, using `coverage_deg`.

Wedges with no centre get `depth_mean_mm`, the mean distance below the periosteum.

Tests (standard library, and Node for the second):

    python3 measure/tools/test_import.py       importer against the synthetic fixtures and older export versions
    python3 measure/tools/test_geometry.py     tool against importer (same numbers and sizes), and both against simulated
                                               intact, broken and crushed sections; add folders of exports to compare those too

`geometry.js` holds the rules that `import_exports.py` mirrors: change both, then run the second test.

## Not yet

A picture glossary with example crops for each answer; a sign of how certain an automatic mark number is; matching close-ups to
their section to check scale bars; a JSON Schema file; osteon outlines (not just canals); and the feature finder tested on
crossed-polar images.
