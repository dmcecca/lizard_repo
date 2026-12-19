# Data

This folder holds the input files read by the scripts in `R/`. They are included in the repository, so no files need to be downloaded or moved before running the code.

| File | Used by | Contents |
|---|---|---|
| `lizard.fish.benthos.latest.csv` | all scripts | Fish and benthic survey data (described below) |
| `fish_coral_pairs_figure6.csv` | 06, 07 (via `brt_pairs()` in `00_setup.R`) | The 88 fish species × coral genus pairs analysed in the exposure contrasts (06) and the temporal models (07): for each fish species, the coral genera identified as highly influential in the species BRTs (05). Columns: `coral`, `fish` |

## `lizard.fish.benthos.latest.csv`

One row per transect per survey year: 14 sites × 2 depth strata × 3 transects × 4 years (2011, 2015, 2017, 2020) = 336 rows. Column names use dots in place of spaces (e.g. `Chromis.viridis`).

**Survey design**

| Column | Description |
|---|---|
| `d` | Row number |
| `Site` | Site name (14 sites) |
| `Exposure` | Exposure zone of the site: Exposed (4 sites), Oblique (3), Sheltered (4), Lagoon (3) |
| `Year` | Survey year |
| `Depth` | Depth stratum: `shallow` or `deep` |
| `Transect` | Transect number within site and depth (1–3) |

**Benthic cover** (percentage cover per transect)

| Columns | Description |
|---|---|
| `Acanthastrea` … `Heliopora` (53 columns) | Cover of each hard coral genus, plus `Fire.coral` (*Millepora*) and `Heliopora` |
| `Coral.genera` | Number of coral genera recorded on the transect (generic richness) |
| `Calcareous.algae` … `Zooanthid` | Other benthic categories (algae, rubble, sand, soft coral, sponge, etc.) |
| `Total.scl.coral.cover`, `Total.HCC`, `Total.algae` | Total scleractinian coral cover, total hard coral cover and total algal cover |

The benthic ordination (script 03) excludes the Resort site.

**Fish** (individuals per 1000 m²)

| Columns | Description |
|---|---|
| `Abudefduf.sexfasciatus` … `Zebrasoma.veliferum` (331 columns) | Density of each fish species. Species were counted in a 5 m × 50 m belt (250 m²) or, for small site-attached species (mainly Pomacentridae), a 1 m × 50 m belt (50 m²); counts were multiplied by 4 or 20, respectively, to give individuals per 1000 m². Scripts 06 and 07 divide these values back to raw counts and use log(surveyed area) as a model offset. Schooling taxa are excluded (see Methods) |
| `Total.density`, `Species.richness`, `Total.biomass` | Sum of the species columns, number of species, and total biomass (kg per 1000 m²) |
| `Acanthuridae` … `Zanclidae` | Density by family (these totals include schooling taxa, so `Pomacentridae` can exceed `Total.density`) |
| `Omnivore` … `Grazer` | Density by trophic group (Table S1) |
| `B_Benthic.invertivore` … `B_Corallivore` | Biomass by trophic group (kg per 1000 m²) |

Biomass was calculated from estimated lengths using length–weight relationships (see Methods).
