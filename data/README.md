# Data

All sources were read on 24 December 2026. The tables are plain CSV files in UTF-8. Positions are
in degrees (J2000), dates in Universal Time.

## Results

| File | Rows | Contents |
|---|---:|---|
| `plates_1907_1908.csv` | 126 | Every plate of the light curves from March 1907 to December 1908: limit, image, offset, and whether it shows the star. `time_utc` is the middle of the exposure |
| `star_1908.csv` | 20 | The star of 1908: days since 9 April 1908 (04:26), and magnitude |
| `limits_1908.csv` | 31 | Plates around that time without an image within 10 arcsec, if they reach magnitude 12.6 |
| `other_images.csv` | 19 | Plates of other dates with an image within 10 arcsec |
| `searched_novae.csv` | 662 | The novae of the search, with the year of the known eruption |
| `search_events.csv` | 40 | Every event that the search returned, and its explanation |

## Plate archive

| File | Rows | Contents |
|---|---:|---|
| `dasch_light_curves.csv.gz` | 28,786 | Light curves of eight catalogue stars at and around the position, 1889 to 1989: limit, magnitude, measured position and quality flags. A row without magnitude is a plate without an image of that star. The search used the six stars of the catalogue based on APASS |
| `images_farther_stars.csv` | 14 | Images within 10 arcsec of the position in the light curves of the 26 other catalogue stars within 40 arcsec. The search did not use them |
| `dasch_catalogue_stars.csv` | 288 | The stars of the two reference catalogues of the archive near the position |
| `test_plates.csv` | 148 | The 76 unused plates of Section 4 and the first 72 control plates |
| `test_plate_images.csv` | 133 | All images within 60 arcsec of the position on these plates |
| `random_control_plates.csv` | 219 | The control plates drawn at random, in the order drawn. The 200 marked `counted` are used |
| `plate_records.csv` | 126 | Telescope, middle and length of the exposure, and plate class |
| `plate_images_15arcmin.npz` | 7 arrays | Scans of the seven plates measured in Section 3, 625 by 625 pixels of 1.44 arcsec |
| `plate_images_3arcmin.npz` | 10 arrays | Smaller scans, 125 by 125 pixels. Eight of them are shown in Figure 1 |

The magnitudes are the values `magcal_magdep` of the archive, the limits the values
`limiting_mag_local`. In a plate name the letters give the telescope: `a` is the 24-inch Bruce,
`am` the 1-inch Cooke and `b` the 8-inch Bache. The archive corrects `jd` to the time at the Sun if
the plate has an image, so it can differ from `time_utc` by up to 6 minutes. In the image arrays the
first row is the southernmost, and east is to the left.

## Other sources

| File | Rows | Contents |
|---|---:|---|
| `gaia_dr4_stars.csv` | 105 | Gaia DR4 stars within 20 arcsec. The first row is the counterpart of the nova |
| `gaia_dr4_epoch_photometry.csv` | 234 | G magnitudes of the nova and of its neighbour, by Julian date |
| `gaia_dr3_reference_stars.csv` | 5,799 | Gaia DR3 stars brighter than magnitude 17 within 12 arcmin |
| `aavso_2017_blue.csv` | 60 | Nightly medians of the blue magnitudes of 2017. `day` counts from the first bright measure of Gaia on 13 May 2017 |

## Sources and terms

- **DASCH**, Digital Access to a Sky Century @ Harvard, Data Release 7,
  [dasch.cfa.harvard.edu](https://dasch.cfa.harvard.edu/). Partially supported by NSF grants
  AST-0407380, AST-0909073, and AST-1313370, and for Data Release 7 by the Smithsonian American
  Women's History Initiative Pool. DASCH names no licence for its data. This is an extract for one
  position.
- **Gaia**, European Space Agency, processed by the Gaia Data Processing and Analysis Consortium
  (DPAC). Credit: ESA/Gaia/DPAC, [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/).
- **AAVSO International Database**, [aavso.org](https://www.aavso.org/). Only nightly medians are given
  here.
- **International Variable Star Index (VSX)**, operated at AAVSO,
  [vsx.aavso.org](https://vsx.aavso.org/), version of 18 October 2026. Names, positions, types and
  epochs of the novae. Some years of eruption are from the General Catalogue of Variable Stars.
