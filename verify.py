#!/usr/bin/env python3
"""Verifier for "A Star of Magnitude 12 at the Position of Nova V1405 Centauri
in 1908".

Recomputes the numbers of the paper from the files in data/:

  Section 2  Table 1, the plates of 1907 and 1908 with and without the star,
             and images near the position on the plates of other years
  Section 3  Table 2, the position of the star against Gaia stars
  Section 4  Table 3, the test on unused plates, and 272 control plates
  Section 5  the light of 1908 against the eruption of 2017, and the points
             of Figure 2
  Section 6  the neighbouring star, chance alignments, and the brightness at
             the distance of the nova
  Section 7  the catalogue stars under which the archive files the images

Section 10 of the paper names the statements that these files do not cover.

Usage:
    python3 -I -B verify.py

Python 3.9 or later with NumPy. Takes a few seconds.
"""
import csv
import gzip
import math
import statistics
from collections import Counter, defaultdict
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

NOVA = (200.23064, -63.70531)           # catalogue position of V1405 Cen, J2000, degrees
NOVA_ID = "5865168929682606976"         # its counterpart in Gaia DR4
NEIGHBOUR_ID = "5865168895306463488"
NEAR = 10.0                             # arcsec: an image this close belongs to the position
UNCOUNTED = "b39231"                    # 23 June 1908, may be the neighbouring star
TELESCOPES = {"a": "24-inch Bruce", "am": "1-inch Cooke", "b": "8-inch Bache"}

# Table 1 as printed: middle of the exposure, plate, telescope, limit, magnitude, arcsec east and north
TABLE_1 = [
    ("1908-04-09 04:26", "am05375", "1-inch Cooke", 13.31, 11.94, 1.7, -0.6),
    ("1908-04-10 06:04", "a08612", "24-inch Bruce", 13.60, 12.08, 0.3, 0.1),
    ("1908-04-11 06:31", "am05388", "1-inch Cooke", 12.95, 12.62, 5.1, 5.8),
    ("1908-04-24 06:21", "am05402", "1-inch Cooke", 13.80, 12.56, 0.3, 1.8),
    ("1908-04-27 03:38", "b38770", "8-inch Bache", 13.58, 12.78, 1.5, 0.7),
    ("1908-04-27 05:52", "b38780", "8-inch Bache", 13.35, 12.99, 0.7, 0.6),
    ("1908-05-07 02:41", "b38836", "8-inch Bache", 15.62, 12.31, 2.6, 0.5),
    ("1908-05-07 03:30", "b38837", "8-inch Bache", 14.68, 12.40, 2.1, -0.4),
    ("1908-05-08 06:06", "am05442", "1-inch Cooke", 12.55, 12.36, -4.4, -5.6),
    ("1908-05-10 01:46", "b38902", "8-inch Bache", 14.41, 12.78, 1.8, 0.6),
    ("1908-05-10 03:22", "b38905", "8-inch Bache", 13.72, 12.87, 2.0, 0.9),
    ("1908-05-13 03:12", "b38922", "8-inch Bache", 14.66, 13.22, 2.4, -0.8),
    ("1908-05-21 04:24", "b38960", "8-inch Bache", 13.12, 13.60, 5.0, 1.7),
    ("1908-05-29 23:49", "b39042", "8-inch Bache", 13.65, 13.64, 4.4, 0.9),
    ("1908-05-30 00:46", "b39043", "8-inch Bache", 13.93, 13.70, 7.0, -1.1),
    ("1908-05-30 01:26", "b39044", "8-inch Bache", 13.81, 13.80, 0.5, -0.5),
    ("1908-05-30 02:35", "b39045", "8-inch Bache", 14.19, 14.01, 4.9, -0.6),
    ("1908-05-30 03:34", "b39046", "8-inch Bache", 14.10, 13.66, 5.8, 0.2),
    ("1908-05-30 04:31", "b39047", "8-inch Bache", 13.87, 13.86, 3.9, 2.2),
    ("1908-06-08 05:03", "b39124", "8-inch Bache", 14.91, 14.33, 1.3, 3.3)]

passed, failed = [], []


def check(label, value, expected, tolerance=None):
    """Compares a recomputed value, or a tuple of values, with the paper."""
    if tolerance is None:
        good, shown = value == expected, value
    else:
        pairs = list(zip(np.atleast_1d(value), np.atleast_1d(expected)))
        good = all(abs(a - b) <= tolerance for a, b in pairs)
        digits = max(2, -math.floor(math.log10(tolerance)))
        shown = " ".join(f"{a:.{digits}f}" for a, _ in pairs)
    (passed if good else failed).append(label)
    note = "" if good else f", the paper has {expected}"
    print(f"  [{'PASS' if good else 'FAIL'}] {label}: {shown}{note}")


# ---------------------------------------------------------------------------
# Reading the data
# ---------------------------------------------------------------------------

def table(name):
    opened = gzip.open if name.endswith(".gz") else open
    with opened(DATA / name, "rt", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def number(text):
    return float(text) if text else None


def julian(day):
    """Julian date of a calendar date at 0 h."""
    return (datetime.strptime(day, "%Y-%m-%d") - datetime(1858, 11, 17)).days + 2400000.5


def calendar(jd):
    return (datetime(1858, 11, 17) + timedelta(days=jd - 2400000.5)).strftime("%Y-%m-%d")


def offset(ra, dec, origin=NOVA):
    """Arcseconds east and north of a position."""
    middle = math.radians((dec + origin[1]) / 2)
    return (ra - origin[0]) * math.cos(middle) * 3600, (dec - origin[1]) * 3600


def exposure_middles():
    """Middle of the exposures in Universal Time, to the nearest minute."""
    middles = {}
    for row in table("plate_records.csv"):
        moment = datetime.strptime(row["exposure_middle_utc"][:19], "%Y-%m-%dT%H:%M:%S")
        middles[row["plate"]] = (moment + timedelta(seconds=30)).strftime("%Y-%m-%d %H:%M")
    return middles


class Plate:
    """One plate: date, limiting magnitude near the nova and the image nearest to it."""

    def __init__(self, name, jd):
        self.name, self.jd, self.limit, self.image = name, jd, None, None

    @property
    def series(self):
        return self.name.rstrip("0123456789")

    def add_limit(self, limit):
        if limit is not None and (self.limit is None or limit < self.limit):
            self.limit = limit

    def add_image(self, magnitude, ra, dec, filed_under, unused=False):
        east, north = offset(ra, dec)
        image = {"magnitude": magnitude, "east": east, "north": north, "ra": ra, "dec": dec,
                 "separation": math.hypot(east, north), "star": filed_under, "unused": unused}
        if image["separation"] <= NEAR and (self.image is None
                                            or image["separation"] < self.image["separation"]):
            self.image = image


def read_plates():
    """All plates of the light curves, and the images found on the test plates."""
    catalogue = {row["star"]: row for row in table("dasch_catalogue_stars.csv")}
    plates = {}
    for row in table("dasch_light_curves.csv.gz"):
        if catalogue[row["star"]]["catalogue"] != "apass":
            continue
        plate = plates.setdefault(row["plate"], Plate(row["plate"], float(row["jd"])))
        plate.add_limit(number(row["limiting_magnitude"]))
        if row["magnitude"] and row["ra"]:
            plate.add_image(float(row["magnitude"]), float(row["ra"]), float(row["dec"]), row["star"])
    names = {row["number"]: row["star"] for row in catalogue.values() if row["catalogue"] == "apass"}
    tests = {row["plate"]: row for row in table("test_plates.csv")}
    for row in table("test_plate_images.csv"):
        if row["set"] != "test" or not row["magnitude"] or float(row["separation_arcsec"]) > NEAR:
            continue
        if row["plate"] not in plates:
            plates[row["plate"]] = Plate(row["plate"], float(tests[row["plate"]]["jd"]))
            plates[row["plate"]].add_limit(number(tests[row["plate"]]["limit_near_the_nova"]))
        plates[row["plate"]].add_image(float(row["magnitude"]), float(row["ra"]), float(row["dec"]),
                                       names.get(row["catalogue_number"], "none"), unused=True)
    return sorted(plates.values(), key=lambda plate: plate.jd)


def read_farther_images():
    """Images within 10 arcsec of the position that the archive files under the 26 catalogue
    stars within 40 arcsec whose light curves were not used in the search."""
    stars = {row["star"]: row for row in table("dasch_catalogue_stars.csv")}
    images = []
    for row in table("images_farther_stars.csv"):
        east, north = offset(float(row["ra"]), float(row["dec"]))
        images.append({"plate": row["plate"], "jd": float(row["jd"]), "date": calendar(float(row["jd"])),
                       "limit": float(row["limiting_magnitude"]), "magnitude": float(row["magnitude"]),
                       "east": east, "north": north, "separation": math.hypot(east, north),
                       "star_separation": float(stars[row["star"]]["separation_arcsec"])})
    return images


def images_just_outside(names):
    """Images between 10 and 12 arcsec from the position on the given plates."""
    found = set()
    for row in table("dasch_light_curves.csv.gz") + table("test_plate_images.csv"):
        if row["plate"] in names and row["magnitude"] and row["ra"]:
            separation = math.hypot(*offset(float(row["ra"]), float(row["dec"])))
            if NEAR < separation <= 12:
                found.add((row["plate"], round(float(row["magnitude"]), 1), round(separation, 1)))
    return sorted(found)


def summary(plate):
    """What the supplied tables give for a plate."""
    limit = None if plate.limit is None else round(plate.limit, 2)
    if not plate.image:
        return plate.name, calendar(plate.jd), limit, None, None, None
    return (plate.name, calendar(plate.jd), limit, round(plate.image["magnitude"], 2),
            round(plate.image["east"], 1), round(plate.image["north"], 1))


def supplied(name):
    """The same values from a supplied table."""
    return [(row["plate"], row["date"], number(row["limiting_magnitude"]), number(row["magnitude"]),
             number(row["arcsec_east"]), number(row["arcsec_north"])) for row in table(name)]


# ---------------------------------------------------------------------------
# Section 2: the plates
# ---------------------------------------------------------------------------

def is_neighbour(image):
    """Whether an image has the place and the brightness of the neighbouring star."""
    east, north = offset(*neighbour_position())
    return image["magnitude"] >= 14.2 and math.hypot(image["east"] - east, image["north"] - north) < 10


def section_plates(plates):
    print("Section 2: the plates")
    novae, events = table("searched_novae.csv"), table("search_events.csv")
    check("novae searched", len(novae), 662)
    kinds = Counter(kind for _, kind in {(row["name"], row["explanation"]) for row in events})
    check("novae with an event, by explanation", dict(sorted(kinds.items())),
          {"comparison position": 1, "excluded by deeper plates": 4, "fails the test": 1, "known eruption": 16,
           "neighbouring star": 6, "passes the test": 1, "undecided": 2})
    window = [p for p in plates if julian("1907-03-01") <= p.jd < julian("1909-01-01")]
    months = [p for p in window if "1908-04-09" <= calendar(p.jd) <= "1908-06-08"]
    star = [p for p in months if p.image]
    check("plates from March 1907 to December 1908", len(window), 126)
    check("plates from 9 April to 8 June 1908", len(months), 59)
    check("plates that show the star", len(star), 20)
    check("nights", len({int(p.jd) for p in star}), 12)
    check("plates by telescope", dict(sorted(Counter(TELESCOPES[p.series] for p in star).items())),
          {"1-inch Cooke": 4, "24-inch Bruce": 1, "8-inch Bache": 15})
    middles = exposure_middles()
    rows = [(middles[p.name], p.name, TELESCOPES[p.series], *summary(p)[2:]) for p in star]
    check("rows of Table 1 that agree with the data", sum(row in TABLE_1 for row in rows), 20)
    check("marked plates, image not in the light curves of the search",
          [p.name for p in star if p.image["unused"]], ["am05402", "b38837", "b39043"])
    for label, plate, expected in (("first", star[0], ("1908-04-09", "am05375", 11.94)),
                                   ("last", star[-1], ("1908-06-08", "b39124", 14.33))):
        check(f"{label} plate", (calendar(plate.jd), plate.name, round(plate.image["magnitude"], 2)), expected)
    check("plates with the star at least 0.5 magnitudes above the limit",
          sum(p.limit - p.image["magnitude"] >= 0.5 for p in star), 10)

    # The plates of these two months without the star, against its brightness at the time
    times, light = [p.jd for p in star], [p.image["magnitude"] for p in star]
    margins = {p.name: p.limit - np.interp(p.jd, times, light) for p in months if not p.image and p.limit}
    deep_enough = [name for name, margin in margins.items() if margin >= 0]
    check("plates without the star", len(months) - len(star), 39)
    check("of these too shallow and deep enough",
          (len(months) - len(star) - len(deep_enough), len(deep_enough)), (35, 4))
    check("largest margin of the deep ones, magnitudes", float(max(margins.values())), 0.5, 0.05)
    check("images just outside 10 arcsec on the deep ones: plate, magnitude, arcsec",
          images_just_outside(deep_enough), [("am05482", 13.4, 11.1), ("b38855", 12.6, 10.1)])

    farther = read_farther_images()
    before = [p for p in window if p.jd < star[0].jd - 0.5]
    check("plates from March 1907 to 7 April 1908, and images on them in the light curves of the search",
          (len(before), sum(p.image is not None for p in before)), (35, 0))
    check("image on them filed under another star: date, plate, magnitude, arcsec to that star",
          [(i["date"], i["plate"], round(i["magnitude"], 1), round(i["star_separation"])) for i in farther
           if before[0].jd <= i["jd"] <= before[-1].jd], [("1908-02-28", "am05313", 11.9, 28)])
    check("plates of this time with a limit of 14.5 or fainter",
          [(calendar(p.jd), round(p.limit, 1)) for p in before if p.limit >= 14.5],
          [("1907-03-17", 14.8), ("1907-05-09", 15.2), ("1907-07-03", 15.1)])
    last = max((p for p in before if p.jd > star[0].jd - 14), key=lambda p: p.limit)
    check("deepest plate of the 14 days before", (calendar(last.jd), last.name, round(last.limit, 2)),
          ("1908-04-02", "am05355", 12.82))
    june = next(p for p in window if p.name == UNCOUNTED)
    check("plate of 23 June, not counted",
          (round(june.image["magnitude"], 2), round(june.image["separation"], 1)), (14.61, 4.6))
    after = [p for p in window if 1 < p.jd - june.jd <= 31 and p.limit >= 14.5]
    check("plates of limit 14.5 or fainter in the 30 days after 23 June, and the neighbour on them",
          (len(after), sum(bool(p.image) and is_neighbour(p.image) for p in after)), (7, 1))

    # The table supplied with the paper
    check("plates_1907_1908.csv agrees", supplied("plates_1907_1908.csv") == [summary(p) for p in window], True)
    recorded = [row for row in table("plates_1907_1908.csv") if row["plate"] in middles]
    agreeing = [row for row in recorded if f"{row['date']} {row['time_utc']}" == middles[row["plate"]]]
    check("times in it that agree with the exposure records, of all such plates",
          (len(agreeing), len(recorded)), (85, 85))
    return star


def section_other_years(plates, star):
    """Images near the position on all other dates, and those filed under stars farther away."""
    farther = read_farther_images()
    other = [p for p in plates if p.image and p not in star and p.name != UNCOUNTED]
    remaining = [p for p in other if not is_neighbour(p.image)]
    check("plates in the light curves, 1889 to 1989", len(plates), 3672)
    check("years covered", (calendar(plates[0].jd)[:4], calendar(plates[-1].jd)[:4]), ("1889", "1989"))
    check("plates of other dates with an image within 10 arcsec", len(other), 19)
    check("of these at the place and brightness of the neighbour", len(other) - len(remaining), 14)
    check("the other five", [(calendar(p.jd), p.name, round(p.image["magnitude"], 1)) for p in remaining],
          [("1897-06-01", "b19286", 14.9), ("1940-01-23", "rb09359", 12.7), ("1947-04-15", "a25694", 13.6),
           ("1948-04-02", "bi04201", 12.3), ("1948-04-09", "b73487", 14.9)])

    def empty(first, last, limit=0.0):
        """Plates between two dates that are deeper than a limit and have no image at the position."""
        return [p for p in plates if first <= calendar(p.jd) <= last and not p.image and (p.limit or 0) > limit]
    check("empty plates of June 1897 that are deeper than that of 1 June",
          [p.name for p in empty("1897-06-01", "1897-06-30", remaining[0].limit)], ["b19561", "a02507"])
    check("empty plates of 2 April 1948 that are deeper",
          len(empty("1948-04-02", "1948-04-02", remaining[3].limit)), 3)

    # Images filed under the other catalogue stars within 40 arcsec
    near_stars = [row for row in table("dasch_catalogue_stars.csv")
                  if row["catalogue"] == "apass" and float(row["separation_arcsec"]) <= 40]
    used = sum(row["light_curve"] == "yes" for row in near_stars)
    check("catalogue stars within 40 arcsec, used in the search and others", (used, len(near_stars) - used), (6, 26))
    check("images at the position filed under the others", len(farther), 14)
    check("of these in Table 1", sum(i["plate"] in {p.name for p in star} for i in farther), 3)
    event = [i for i in farther if i["date"][:4] == "1939"]
    check("of 1939: date, magnitude, arcsec to the star",
          [(i["date"], round(i["magnitude"], 1), round(i["star_separation"])) for i in event],
          [("1939-11-19", 12.1, 28), ("1939-12-16", 12.3, 26), ("1939-12-21", 12.1, 28)])
    check("all three within 7 arcsec of the position", max(i["separation"] for i in event) < 7, True)
    check("empty plates before and after: date, limit",
          [(calendar(p.jd), round(p.limit, 1)) for p in plates
           if p.name in ("am20149", "rb09167", "am20385") and not p.image],
          [("1939-09-15", 13.9), ("1939-09-22", 13.9), ("1940-02-12", 13.9)])
    check("at the place and brightness of the neighbour", sum(is_neighbour(i) for i in farther), 4)
    last_three = [i for i in farther if i["date"] > "1908-12-31" and i not in event and not is_neighbour(i)]
    check("years of the last three", [i["date"][:4] for i in last_three], ["1931", "1942", "1971"])
    check("of these with a deeper empty plate within ten days",
          sum(bool(empty(calendar(i["jd"] - 10), calendar(i["jd"] + 10), i["limit"])) for i in last_three), 3)

    covered = {int(calendar(p.jd)[:4]) for p in plates if p.limit and p.limit >= 13.5}
    without = [year for year in range(1890, 1990) if year not in covered]
    check("years from 1890 to 1989 without a plate of limit 13.5", len(without), 30)
    check("1955 to 1969 and 1972 to 1977 among them",
          set(without) >= {*range(1955, 1970), *range(1972, 1978)}, True)

    check("other_images.csv agrees", supplied("other_images.csv") == [summary(p) for p in other], True)


# ---------------------------------------------------------------------------
# Section 3: the position
# ---------------------------------------------------------------------------

PIXEL = 1.44            # arcsec per pixel of the plate images, which are centred on NOVA


def gaia(source):
    return next(row for row in table("gaia_dr4_stars.csv") if row["source_id"] == source)


def neighbour_position():
    row = gaia(NEIGHBOUR_ID)
    return float(row["ra"]), float(row["dec"])


def nova_at(jd):
    """Position of the Gaia counterpart, moved back from 2017.5 by its proper motion."""
    row, years = gaia(NOVA_ID), 2000 + (jd - 2451545) / 365.25 - 2017.5
    dec = float(row["dec"]) + float(row["pm_dec"]) * years / 3.6e6
    ra = float(row["ra"]) + float(row["pm_ra"]) * years / 3.6e6 / math.cos(math.radians(float(row["dec"])))
    return ra, dec


def tangent(ra, dec):
    """Position on the plane of a plate, in arcsec east and north of the image centre."""
    turn, dec, dec0 = np.radians(ra - NOVA[0]), np.radians(dec), math.radians(NOVA[1])
    scale = 206264.806 / (math.sin(dec0) * np.sin(dec) + math.cos(dec0) * np.cos(dec) * np.cos(turn))
    return (np.cos(dec) * np.sin(turn) * scale,
            (math.cos(dec0) * np.sin(dec) - math.sin(dec0) * np.cos(dec) * np.cos(turn)) * scale)


def reference_stars(jd):
    """Isolated Gaia stars of magnitude 10 to 14.8 near the nova, at the date of a plate."""
    rows, years = table("gaia_dr3_reference_stars.csv"), 2000 + (jd - 2451545) / 365.25 - 2016
    ra, dec, pm_ra, pm_dec, g = (np.array([number(row[key]) or 0.0 for row in rows])
                                 for key in ("ra", "dec", "pm_ra", "pm_dec", "g"))
    east, north = tangent(ra + pm_ra * years / 3.6e6 / np.cos(np.radians(dec)), dec + pm_dec * years / 3.6e6)
    chosen = []
    for i in np.flatnonzero((g >= 10) & (g <= 14.8) & (abs(east) <= 400) & (abs(north) <= 400)):
        close = np.hypot(east - east[i], north - north[i]) < 28
        if (close & (g < g[i] + 2)).sum() == 1 and math.hypot(east[i], north[i]) >= 30:
            chosen.append((east[i], north[i]))
    return np.array(chosen)


def centroid(image, x, y, width):
    """Centre of light near a pixel, in a Gaussian window of the given width.

    Returns x, y, the signal in units of the sky noise and the width of the image, or None.
    The window keeps out the light of the neighbour 11 arcsec away.
    """
    row, column, start = int(round(y)), int(round(x)), (x, y)
    if min(row, column) < 34 or max(row, column) > len(image) - 35:
        return None
    part = image[row - 34:row + 35, column - 34:column + 35]
    grid_y, grid_x = np.mgrid[row - 34:row + 35, column - 34:column + 35]
    radius = np.hypot(grid_x - x, grid_y - y)
    sky = part[(radius > 22) & (radius < 32)]
    level = np.median(sky)
    noise = 1.4826 * np.median(abs(sky - level))
    light = part - level

    def window():
        return np.exp(-((grid_x - x) ** 2 + (grid_y - y) ** 2) / (2 * width ** 2))
    for _ in range(40):
        weighted = window() * light
        if weighted.sum() <= 0:
            return None
        step_x = 2 * (weighted * (grid_x - x)).sum() / weighted.sum()
        step_y = 2 * (weighted * (grid_y - y)).sum() / weighted.sum()
        x, y = x + step_x, y + step_y
        if math.hypot(x - start[0], y - start[1]) > 6:
            return None
        if math.hypot(step_x, step_y) < 1e-4:
            break
    weights = window()
    weighted = weights * light
    second = (weighted * ((grid_x - x) ** 2 + (grid_y - y) ** 2)).sum() / weighted.sum()
    signal = weighted.sum() / (noise * math.sqrt((weights ** 2).sum()))
    return x, y, signal, math.sqrt(max(0, second))


def place_on_plate(image, jd):
    """Offset of the star from the nova in arcsec, scatter and number of the reference stars,
    whether five starting points agree, and whether the star is as wide as the reference stars."""
    centre = (len(image) - 1) / 2

    def pixel(east, north):
        return centre - east / PIXEL, centre + north / PIXEL

    def sky(found):
        return (centre - found[0]) * PIXEL, (found[1] - centre) * PIXEL
    stars, width = reference_stars(jd), 3.0
    for _ in range(3):                                      # fit the window to the plate
        found = [centroid(image, *pixel(*star), width) for star in stars]
        good = [i for i, f in enumerate(found) if f and f[2] > 25]
        width = float(np.clip(np.median([found[i][3] for i in good]), 1.5, 4.5))
    places, shifts = stars[good], np.array([sky(found[i]) for i in good]) - stars[good]
    keep = np.ones(len(places), bool)
    for _ in range(8):                                      # linear fit without outliers
        terms = np.c_[np.ones(len(places)), places]
        fit = np.linalg.lstsq(terms[keep], shifts[keep], rcond=None)[0]
        rest = shifts - terms @ fit
        spread = np.sqrt((rest[keep] ** 2).sum(0) / max(1, keep.sum() - 3))
        new = (abs(rest) < 3 * np.maximum(spread, 0.15)).all(1)
        if (new == keep).all():
            break
        keep = new
    east, north = tangent(*nova_at(jd))
    expected = np.array([east, north]) + np.array([1, east, north]) @ fit
    offsets = [np.array(sky(centroid(image, *pixel(*(expected + start)), width))) - expected
               for start in ((0, 0), (3, 0), (-3, 0), (0, 3), (0, -3))]
    agree = max(np.ptp(offsets, axis=0)) < 0.01             # five starting points, one result
    widths = [centroid(image, *pixel(*star), width)[3] for star in stars[good]]
    usual = min(widths) <= centroid(image, *pixel(*expected), width)[3] <= max(widths)
    return offsets[0], math.sqrt((spread ** 2).mean()), int(keep.sum()), agree, usual


def section_position(star):
    print("Section 3: the position")
    printed = {"a08612": (-0.09, 0.17, 0.19, 15), "b38770": (1.00, -0.90, 1.06, 13),
               "b38780": (-0.06, 0.56, 1.01, 13), "b38836": (0.60, -0.10, 0.34, 19),
               "b38837": (0.49, -0.26, 0.39, 19), "b38902": (2.47, -1.77, 1.08, 14),
               "b38905": (0.69, -0.18, 0.94, 16)}
    chosen = [p.name for p in star if p.series in ("a", "b") and p.image["magnitude"] <= 13.0]
    check("plates of the two larger telescopes with the star at 13.0 or brighter", sorted(chosen), sorted(printed))
    images, times = np.load(DATA / "plate_images_15arcmin.npz"), {p.name: p.jd for p in star}
    results, stable, usual_widths, counts = {}, [], [], []
    for name in sorted(printed):
        image = images[name].astype(float)
        if np.percentile(image, 99.9) + np.percentile(image, 0.1) < 2 * np.median(image):
            image = -image                                  # stars must count as positive
        shift, scatter, count, agree, usual = place_on_plate(image, times[name])
        results[name] = shift, scatter
        stable.append(agree)
        usual_widths.append(usual)
        check(f"plate {name}, arcsec east, north, scatter", (*shift, scatter), printed[name][:3], 0.011)
        counts.append(count)
    check("reference stars on these plates", counts, [printed[name][3] for name in sorted(printed)])
    check("five starting points lead to the same place on every plate", all(stable), True)
    check("star as wide as the reference stars on every plate", all(usual_widths), True)

    def weighted_mean(names):
        """Mean offset on some of the plates, arcsec east and north, and the error of each."""
        weights = np.array([1 / results[name][1] ** 2 for name in names])
        east, north = np.average([results[name][0] for name in names], axis=0, weights=weights)
        return east, north, 1 / math.sqrt(weights.sum())
    mean_east, mean_north, error = weighted_mean(results)
    check("weighted mean, arcsec east", mean_east, 0.21, 0.006)
    check("weighted mean, arcsec north", mean_north, 0.00, 0.006)
    check("error of each, arcsec", error, 0.15, 0.006)
    check("mean without b38836 and b38837, arcsec east, north, error",
          weighted_mean([name for name in results if name not in ("b38836", "b38837")]), (0.04, 0.08, 0.18), 0.006)
    here, others = (float(gaia(NOVA_ID)["ra"]), float(gaia(NOVA_ID)["dec"])), []
    for row in table("gaia_dr4_stars.csv"):
        if row["source_id"] != NOVA_ID:
            east, north = offset(float(row["ra"]), float(row["dec"]), here)
            others.append((math.hypot(east, north), float(row["g"] or 99),
                           math.hypot(east - mean_east, north - mean_north)))
    check("distance of the nearest other Gaia star, arcsec", min(o[2] for o in others), 2.3, 0.05)
    within = [o for o in others if o[0] <= 4]
    check("other Gaia stars within 4 arcsec of the nova", len(within), 5)
    check("the brightest of them is fainter than 19.0", min(o[1] for o in within) > 19.0, True)
    bright = min(o for o in others if o[1] < 18)
    check("nearest star brighter than 18: distance", bright[0], 5.8, 0.05)
    check("nearest star brighter than 18: G", bright[1], 16.7, 0.05)
    check("place of the nova in 1908, arcsec east of the catalogue position",
          offset(*nova_at(star[0].jd))[0], 0.7, 0.05)
    filed = [offset(p.image["ra"], p.image["dec"], nova_at(p.jd)) for p in star]
    check("mean offset of the archive positions while brighter than 13.0, arcsec east",
          statistics.mean(e for (e, n), p in zip(filed, star) if p.image["magnitude"] < 13), 0.6, 0.05)
    check("the same while fainter, arcsec east",
          statistics.mean(e for (e, n), p in zip(filed, star) if p.image["magnitude"] >= 13), 3.2, 0.05)


# ---------------------------------------------------------------------------
# Section 4: the test on unused plates
# ---------------------------------------------------------------------------

def colour_filter(plate_class):
    return "1" in plate_class or "2" in plate_class


def expected_light(plates):
    """Prediction from the plates of the search: night medians from 9 April 1908 on, joined
    while the gaps are at most 30 days, with the mean decline continued for 7 days."""
    classes = {row["plate"]: row["plate_class"] for row in table("plate_records.csv")}
    nights, last = defaultdict(list), julian("1908-04-09")
    for plate in plates:
        if plate.jd < last or not plate.image or plate.image["unused"]:
            continue
        if plate.jd - last > 30:
            break
        last = plate.jd
        if not colour_filter(classes.get(plate.name, "")):
            nights[int(plate.jd + 0.5)].append(plate)
    curve = [(statistics.mean(p.jd for p in night), statistics.median(p.image["magnitude"] for p in night))
             for _, night in sorted(nights.items())]
    times, light = zip(*curve)
    decline = max(0.0, (light[-1] - light[0]) / (times[-1] - times[0]))

    def predict(jd):
        if not times[0] - 0.5 <= jd <= times[-1] + 7:
            return None
        return float(np.interp(jd, times, light)) + decline * max(0.0, jd - times[-1])
    return predict


def section_test(plates):
    print("Section 4: the test on unused plates")
    images = defaultdict(list)
    for row in table("test_plate_images.csv"):
        if row["magnitude"] and float(row["separation_arcsec"]) <= NEAR:
            images[row["plate"]].append((float(row["magnitude"]), float(row["separation_arcsec"])))
    predict, rows, counted = expected_light(plates), table("test_plates.csv"), []
    unused = [row for row in rows if row["set"] == "test"]
    for row in sorted(unused, key=lambda row: float(row["jd"])):
        light, limit = predict(float(row["jd"])), number(row["limit_near_the_nova"])
        if (light is None or limit is None or limit < light + 0.7 or colour_filter(row["plate_class"])
                or int(row["stars_within_10_arcmin"] or 0) < 5):
            continue
        hits = [image for image in images[row["plate"]] if abs(image[0] - light) <= 1.0]
        best = min(hits, key=lambda image: abs(image[0] - light)) if hits else (None, None)
        counted.append((row["plate"], round(limit, 2), round(light, 2), round(best[0], 2), round(best[1], 1)))
    check("unused plates in the window", len(unused), 76)
    check("Table 3, deep enough to count: plate, limit, expected, found, arcsec", counted,
          [("am05402", 13.80, 12.83, 12.56, 1.8), ("b38837", 14.72, 12.31, 12.40, 2.1),
           (UNCOUNTED, 15.50, 14.60, 14.61, 4.6)])

    # Control plates of other years: does one show an image within 1.0 of either prediction?
    low, high = 12.31 - 1.0, 12.83 + 1.0
    first = [row["plate"] for row in rows if row["set"] == "control"]
    drawn = table("random_control_plates.csv")
    second = [row for row in drawn if row["status"] == "counted"]
    false = sum(any(low <= magnitude <= high for magnitude, _ in images[plate]) for plate in first)
    false += sum(bool(row["magnitude"]) and low <= float(row["magnitude"]) <= high for row in second)
    check("control plates: before 1908, drawn at random, sum", (len(first), len(second), len(first) + len(second)),
          (72, 200, 272))
    check("control plates with such an image", false, 0)

    # The plates from which the 200 were drawn
    pool = [p for p in plates if p.limit is not None and p.limit >= 12.88 + 0.7 and p.name not in first
            and not julian("1908-03-01") <= p.jd < julian("1909-01-01")]
    images_in_pool = [p.name for p in pool if p.image and not p.image["unused"]
                      and low <= p.image["magnitude"] <= high]
    check("plates from which these were drawn", len(pool), 1386)
    check("images in this range on them, from the light curves", images_in_pool, ["rb09359", "a25694"])
    check("of these drawn", sum(row["plate"] in images_in_pool for row in drawn), 0)


# ---------------------------------------------------------------------------
# Sections 5 to 7: 2017, the surroundings and the archive
# ---------------------------------------------------------------------------

def section_2017(plates, star):
    print("Section 5: the light of 1908 against the eruption of 2017")
    epochs = [(float(r["jd"]), float(r["g"])) for r in table("gaia_dr4_epoch_photometry.csv") if r["star"] == "nova"]
    bright = next(i for i, epoch in enumerate(epochs) if epoch[1] < 12)
    for label, epoch, expected in (("last quiet", epochs[bright - 1], ("2017-03-22", 18.92)),
                                   ("first bright", epochs[bright], ("2017-05-13", 10.27))):
        check(f"{label} Gaia measure of the nova", (calendar(epoch[0]), round(epoch[1], 2)), expected)
    nights = table("aavso_2017_blue.csv")
    then = [(p.jd - star[0].jd, p.image["magnitude"]) for p in star]
    now = [(int(row["night_jd"]) - epochs[bright][0], float(row["median"])) for row in nights]
    check("blue measures of 2017 and nights", (sum(int(row["measures"]) for row in nights), len(nights)), (378, 60))
    check("first of them, days after 13 May", min(float(r["first_jd"]) for r in nights) - epochs[bright][0], 5.4, 0.05)
    check("brightest in 1908 and 2017", (round(min(m for _, m in then), 2),
                                         round(min(float(r["brightest"]) for r in nights), 2)), (11.94, 11.78))
    check("first day at 14.3 or fainter in 1908 and 2017",
          tuple(round(next(day for day, m in curve if m >= 14.3)) for curve in (then, now)), (60, 120))

    # The same day of both events, then the days of 1908 moved by 30 to 50 days
    days_2017, light_2017 = np.array(now).T
    days_1908, light_1908 = np.array(then).T
    shifts = range(30, 51)

    def nova_of_2017(day, shift):
        return np.interp(day + shift, days_2017, light_2017)
    covered = days_1908 >= days_2017[0]
    check("1908 fainter than 2017 on the same day, mean",
          (light_1908 - nova_of_2017(days_1908, 0))[covered].mean(), 0.96, 0.006)
    differences = [light_1908 - nova_of_2017(days_1908, shift) for shift in shifts]
    check("moved by 30 to 50 days: largest mean difference", max(abs(d.mean()) for d in differences), 0.2, 0.05)
    scatters = [math.sqrt((d ** 2).mean()) for d in differences]
    check("lowest and highest scatter", (min(scatters), max(scatters)), (0.4, 0.7), 0.05)
    check("fading of 1908 from 9 April to 8 June", light_1908[-1] - light_1908[0], 2.4, 0.05)
    fading = [nova_of_2017(days_1908[-1], shift) - nova_of_2017(days_1908[0], shift) for shift in shifts]
    check("fading of 2017 on the moved days, lowest and highest", (min(fading), max(fading)), (0.6, 1.5), 0.05)

    # Plates without the star that such a shift would contradict
    limits = {p.name: (p.jd - star[0].jd, p.limit) for p in plates if p.name in ("am05342", "am05355")}
    check("limits of 29 March and 2 April 1908", [limits[name][1] for name in sorted(limits)], (12.64, 12.82), 0.006)
    light = [nova_of_2017(limits[name][0], shift) for name in limits for shift in shifts]
    check("light of 2017 on these days when moved", (min(light), max(light)), (12.0, 12.6), 0.05)
    june = [p for p in plates if "1908-06-23" <= calendar(p.jd) <= "1908-07-31" and not p.image
            and p.limit > nova_of_2017(p.jd - star[0].jd, 30) + 0.5]
    check("later plates that contradict a shift of 30 days: number, first, last",
          (len(june), calendar(june[0].jd), calendar(june[-1].jd)), (5, "1908-06-23", "1908-07-08"))

    quiet = float(gaia(NOVA_ID)["bp"])
    check("quiet star, Gaia BP", quiet, 19.09, 0.006)
    check("quiet star fainter than the star of 1908 by about 7 magnitudes", quiet - min(light_1908), 7, 0.5)
    rows = table("star_1908.csv")
    check("star_1908.csv agrees", [(r["plate"], float(r["day"]), float(r["magnitude"])) for r in rows],
          [(p.name, round(p.jd - star[0].jd, 2), round(p.image["magnitude"], 2)) for p in star])
    shallow = [p for p in plates if not p.image and p.limit and p.limit >= 12.6 and -45 <= p.jd - star[0].jd <= 140]
    check("limits_1908.csv agrees",
          [(r["plate"], float(r["day"]), float(r["limiting_magnitude"])) for r in table("limits_1908.csv")]
          == [(p.name, round(p.jd - star[0].jd, 2), round(p.limit, 2)) for p in shallow], True)


def section_surroundings(star):
    print("Section 6: other explanations")
    here = float(gaia(NOVA_ID)["ra"]), float(gaia(NOVA_ID)["dec"])
    east, north = offset(*neighbour_position(), here)
    check("neighbour, arcsec east", east, 10.3, 0.05)
    check("neighbour, arcsec north", north, -4.9, 0.05)
    light = [float(r["g"]) for r in table("gaia_dr4_epoch_photometry.csv") if r["star"] == "neighbour"]
    check("Gaia measures of the neighbour", len(light), 116)
    check("their range", (round(min(light), 2), round(max(light), 2)), (13.12, 13.13))

    # 400 unrelated novae in one thousandth of the sky, 662 positions, a radius of 1 arcsec
    sky = 4 * math.pi * (math.degrees(1) * 3600) ** 2
    check("expected number of unrelated novae", 662 * math.pi * 400 / (sky / 1000), 0.0016, 0.00005)

    # Absolute magnitude of the star of 1908 at the distance of the nova, without dust
    def absolute(magnitude, parsec, dust=0.0):
        return magnitude - 5 * math.log10(parsec / 10) - dust
    parallax, error = float(gaia(NOVA_ID)["parallax"]), float(gaia(NOVA_ID)["parallax_error"])
    check("parallax and error, milliarcsec", (parallax, error), (0.233, 0.069), 0.001)
    first = star[0].image["magnitude"]
    check("absolute magnitude at the parallax", absolute(first, 1000 / parallax), -1.2, 0.05)
    check("absolute magnitude at the parallax plus three errors",
          absolute(first, 1000 / (parallax + 3 * error)), 0.2, 0.05)

    # V1017 Sgr in outburst: visual magnitude, distance and dust of Salazar and others (2017)
    check("disk outbursts of V1017 Sgr, absolute magnitude", absolute(10.4, 1240, 1.2), -1.3, 0.05)

    # Dust from the visual magnitude, the distance and the absolute magnitude of 2017 in Schaefer (2025)
    visual_dust = absolute(10.90, 7060) - (-6.44)
    blue_dust = 1.32 * visual_dust                          # usual ratio of blue to visual dust
    check("dust toward V1405 Cen, visual and blue magnitudes", (visual_dust, blue_dust), (3, 4), 0.2)
    check("star of 1908 with this dust, absolute magnitude at the parallax",
          absolute(first, 1000 / parallax, blue_dust), -5, 0.4)


def section_archive(star):
    print("Section 7: how the archive files the images")
    stars = {row["star"]: row for row in table("dasch_catalogue_stars.csv")}
    filed = Counter(p.image["star"] for p in star)
    check("images filed under stars at these distances, arcsec",
          sorted((round(float(stars[name]["separation_arcsec"]), 1), count) for name, count in filed.items()),
          [(6.2, 11), (9.6, 6), (14.4, 1), (23.4, 1), (27.9, 1)])
    own = min((row for row in stars.values() if row["catalogue"] == "atlas"),
              key=lambda row: float(row["separation_arcsec"]))
    rows = [row for row in table("dasch_light_curves.csv.gz") if row["star"] == own["star"]]
    check("entry of the nova itself: distance, arcsec", float(own["separation_arcsec"]), 0.04, 0.001)
    check("rows and detections in its light curve", (len(rows), sum(bool(row["magnitude"]) for row in rows)), (3439, 0))


def main():
    plates = read_plates()
    star = section_plates(plates)
    section_other_years(plates, star)
    section_position(star)
    section_test(plates)
    section_2017(plates, star)
    section_surroundings(star)
    section_archive(star)
    print()
    if failed:
        print(f"{len(failed)} OF {len(passed) + len(failed)} CHECKS FAILED")
        raise SystemExit(1)
    print(f"ALL {len(passed)} CHECKS PASSED")


if __name__ == "__main__":
    main()
