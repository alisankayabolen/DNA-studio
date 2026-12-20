# DNA Studio

A plasmid workbench that runs entirely in the browser, on a phone as readily as
on a desktop. Open a map, read the sequence, design primers and guides, plan a
cloning reaction and export what you need to order. Turkish and English.

## What it does

- **Map** — circular and linear views of a plasmid with its features, enzyme
  sites and a selection you can drag. Reads GenBank (`.gb`, `.gbk`, `.ape`),
  FASTA and SnapGene `.dna` files, or plain sequence you paste.
- **Features** — automatic annotation against a built-in parts library, plus
  your own parts; edit, add and re-colour them.
- **Sequence** — translation in six frames, ORF finding, restriction maps,
  GC and melting-temperature readouts, and a local BLAST-style search of the
  plasmid.
- **Primers** — design against a chosen region with Tm, GC, hairpin and dimer
  ΔG, or paste your own and see where they land and what they amplify.
- **gRNA** — scores candidate guides for SpCas9 and base or prime editors,
  writes the chosen guide into the map as a feature, and exports annealing
  oligos ready to order with the vector's overhangs already attached.
- **Cloning** — restriction, Gibson and Golden Gate. The vector can be any map
  you have open, prepared by digestion, by PCR or used as it is; inserts are
  amplified or taken whole. Each junction is previewed before you build, and
  the product opens as a new map with the parent features carried across.
- **Calculators** — ligation ratios, dilutions, transformation efficiency,
  centrifuge g/rpm and the rest of the bench arithmetic.

## How the numbers are made

Melting temperature is nearest-neighbour (SantaLucia 1998) with salt and
primer-concentration correction, not the 4+2 rule. Hairpin and dimer ΔG come
from the same thermodynamic tables. Guide scoring follows Doench 2016 for
on-target and a mismatch-position-weighted score for off-target within the
plasmid; off-target search beyond the plasmid is not attempted locally and the
app says so rather than implying genome-wide specificity.

Gibson overlaps are placed on one side of each junction only, on whichever
fragment is PCR-amplified, which is how the primers are actually ordered.
Golden Gate chains fragments in both directions and warns when two fragments
share an overhang or when a fragment carries extra enzyme sites.

## Running it

Open `index.html` in a browser, or serve the folder over HTTP. There is nothing
to build and no dependencies to install.

The app is one program split across `dna-01.js` … `dna-13.js`, loaded in order,
with `style.css` alongside. The split exists only so that no single file is
awkwardly large; edit the modules, not a bundle. `build-single.sh` concatenates
them back into one self-contained `dna-single.html` when a single file is what
you need.

The parts library lives in `parts/`, split the same way and fetched only when
that panel is opened, so it does not slow the app down.

Served over HTTPS it installs as an app (Chrome and Edge on desktop), which also
registers it as a handler for `.gb`, `.fasta` and `.dna` files so you can open
them by double-clicking. File handling is not supported by Safari or by Chrome
on Android; on those the app still installs and runs offline.

Nothing leaves the device. Maps, parts and settings live in the browser's own
storage on that machine.
