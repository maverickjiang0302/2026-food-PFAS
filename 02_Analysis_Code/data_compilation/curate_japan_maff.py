# -*- coding: utf-8 -*-
"""
Japan Ministry of Agriculture, Forestry and Fisheries (MAFF) survey of PFAS in domestic agricultural, livestock and fishery products → unified-format CSV
Sources (01_Data/01_Raw/Japan_MAFF/):
  D06  MAFF_2025-08_R6_PFAS_domestic_foods.pdf (original name 250828-2.pdf): FY Reiwa 6 (2024), 14 items
       MAFF_2026-09_R7_PFAS_domestic_foods.pdf (original name 260911-2.pdf): FY Reiwa 7 (2025), 29 items;
       the 5 livestock items and sweetfish (ayu) are combined R6+R7 data (n = 90, 75), so the R7 tables are used for them and the R6 entries are not
       Tables 1–4: number of samples, limit of quantification (LOQ), number of samples below LOQ, minimum, median, mean and maximum (ng/kg) of each item
       Annex Table 2 (R6) / Table 4 (R7): limit of detection (LOD) and LOQ of each item class
  D07  MAFF_2023-11_R3-4_PFAS_fishery.pdf (original name index-4.pdf): FY Reiwa 3–4, 80 fishery samples (mixture of 6 fish and shellfish species),
       PFOS and PFOA with mean LB and UB given directly
All are domestic products in distribution (bought at retail or wholesale); PFOS etc. are linear isomers only.

Calculation of the mean (note b below the tables): samples <LOD are set to the LOD and those between LOD and LOQ to the LOQ before taking the arithmetic mean.
This is exactly the EFSA UB (<LOD→LOD, <LOQ→LOQ), so UB = reported mean.
LB (non-quantified as 0) cannot be obtained directly, because only the total number <LOQ is known, not how many of them are <LOD:
  LB min = (mean×n − n(<LOQ)×LOQ)/n, LB max = (mean×n − n(<LOQ)×LOD)/n (both not below 0)
  LB is taken as the midpoint of the two, with the range written in source_detail; LB = 0 when all are <LOQ.
Sweetfish (ayu): PFOS, PFOA and PFNA use the data "without 3 outlying high values" (given separately in the report, cause under investigation); the mean including the outliers is written in source_detail.
Output: 01_Data/01_Raw/Japan_MAFF/JPN_MAFF_PFAS_curated.csv (read automatically by step4)
"""
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "01_Data" / "01_Raw" / "Japan_MAFF" / "JPN_MAFF_PFAS_curated.csv"

# year, item (Japanese name as in the report), compound, number of samples, LOQ (ng/kg), number below LOQ, mean (ng/kg) — copied row by row from Tables 1–4
DATA = [
    ('R6', 'コメ', 'PFOS', 60, '15', 60, 5.0),
    ('R6', 'バレイショ', 'PFOS', 30, '15', 30, 5.0),
    ('R6', 'キャベツ', 'PFOS', 30, '15', 30, 5.0),
    ('R6', 'トマト', 'PFOS', 30, '15', 30, 5.0),
    ('R6', 'マイワシ', 'PFOS', 60, '20', 0, 270.0),
    ('R6', 'マダラ', 'PFOS', 60, '15', 8, 58.0),
    ('R6', 'カツオ', 'PFOS', 30, '15', 0, 470.0),
    ('R6', 'アサリ', 'PFOS', 30, '15', 9, 84.0),
    ('R6', 'コメ', 'PFOA', 60, '10', 57, 6.1),
    ('R6', 'バレイショ', 'PFOA', 30, '10', 30, 6.2),
    ('R6', 'キャベツ', 'PFOA', 30, '10', 30, 5.0),
    ('R6', 'トマト', 'PFOA', 30, '10', 24, 8.2),
    ('R6', 'マイワシ', 'PFOA', 60, '20', 0, 140.0),
    ('R6', 'マダラ', 'PFOA', 60, '20', 46, 17.0),
    ('R6', 'カツオ', 'PFOA', 30, '20', 23, 18.0),
    ('R6', 'アサリ', 'PFOA', 30, '20', 0, 2500.0),
    ('R6', 'コメ', 'PFHxS', 60, '15', 60, 5.0),
    ('R6', 'バレイショ', 'PFHxS', 30, '15', 30, 5.0),
    ('R6', 'キャベツ', 'PFHxS', 30, '15', 30, 5.0),
    ('R6', 'トマト', 'PFHxS', 30, '15', 30, 5.0),
    ('R6', 'マイワシ', 'PFHxS', 60, '20', 54, 13.0),
    ('R6', 'マダラ', 'PFHxS', 60, '15', 60, 10.0),
    ('R6', 'カツオ', 'PFHxS', 30, '15', 29, 11.0),
    ('R6', 'アサリ', 'PFHxS', 30, '15', 11, 31.0),
    ('R6', 'コメ', 'PFNA', 60, '20', 60, 10.0),
    ('R6', 'バレイショ', 'PFNA', 30, '15', 30, 10.0),
    ('R6', 'キャベツ', 'PFNA', 30, '15', 30, 10.0),
    ('R6', 'トマト', 'PFNA', 30, '15', 30, 10.0),
    ('R6', 'マイワシ', 'PFNA', 60, '20', 0, 210.0),
    ('R6', 'マダラ', 'PFNA', 60, '20', 1, 70.0),
    ('R6', 'カツオ', 'PFNA', 30, '20', 1, 57.0),
    ('R6', 'アサリ', 'PFNA', 30, '20', 0, 210.0),
    ('R7', '小麦', 'PFOS', 30, '15', 30, 5.0),
    ('R7', '大豆', 'PFOS', 30, '15', 30, 5.0),
    ('R7', 'ダイコン', 'PFOS', 30, '20', 30, 10.0),
    ('R7', 'ニンジン', 'PFOS', 30, '20', 30, 10.0),
    ('R7', 'サトイモ', 'PFOS', 30, '15', 30, 5.0),
    ('R7', 'ホウレンソウ', 'PFOS', 30, '20', 30, 10.0),
    ('R7', 'ハクサイ', 'PFOS', 30, '15', 30, 5.0),
    ('R7', 'ブロッコリー', 'PFOS', 30, '20', 30, 10.0),
    ('R7', 'タマネギ', 'PFOS', 30, '20', 30, 10.0),
    ('R7', 'キュウリ', 'PFOS', 30, '15', 30, 5.0),
    ('R7', 'ナス', 'PFOS', 30, '15', 30, 5.0),
    ('R7', 'リンゴ', 'PFOS', 30, '15', 30, 5.0),
    ('R7', 'ミカン', 'PFOS', 30, '15', 30, 5.0),
    ('R7', '牛肉', 'PFOS', 90, '10', 79, 8.0),
    ('R7', '豚肉', 'PFOS', 90, '10', 83, 6.1),
    ('R7', '鶏肉', 'PFOS', 90, '10', 71, 12.0),
    ('R7', '鶏卵', 'PFOS', 90, '20', 42, 120.0),
    ('R7', '牛乳', 'PFOS', 90, '20', 90, 10.0),
    ('R7', 'マサバ', 'PFOS', 30, '20', 0, 400.0),
    ('R7', 'マダイ', 'PFOS', 30, '15', 22, 12.0),
    ('R7', 'ギンザケ', 'PFOS', 30, '20', 1, 56.0),
    ('R7', 'クロマグロ', 'PFOS', 30, '15', 3, 140.0),
    ('R7', 'ブリ', 'PFOS', 30, '15', 1, 72.0),
    ('R7', 'ニジマス', 'PFOS', 30, '20', 0, 120.0),
    ('R7', 'マゴイ', 'PFOS', 30, '15', 0, 310.0),
    ('R7', 'アユ', 'PFOS', 75, '20～30', 1, 3600.0),
    ('R7', 'アユ（特異値除く）', 'PFOS', 72, '20～30', 1, 610.0),
    ('R7', 'ホタテガイ', 'PFOS', 30, '20', 23, 31.0),
    ('R7', 'マガキ', 'PFOS', 30, '15', 10, 28.0),
    ('R7', 'ワカメ加工品', 'PFOS', 30, '20', 16, 46.0),
    ('R7', '小麦', 'PFOA', 30, '10', 30, 6.8),
    ('R7', '大豆', 'PFOA', 30, '10', 29, 5.5),
    ('R7', 'ダイコン', 'PFOA', 30, '20', 30, 10.0),
    ('R7', 'ニンジン', 'PFOA', 30, '20', 29, 11.0),
    ('R7', 'サトイモ', 'PFOA', 30, '10', 28, 6.7),
    ('R7', 'ホウレンソウ', 'PFOA', 30, '20', 23, 19.0),
    ('R7', 'ハクサイ', 'PFOA', 30, '10', 30, 5.5),
    ('R7', 'ブロッコリー', 'PFOA', 30, '20', 29, 10.0),
    ('R7', 'タマネギ', 'PFOA', 30, '20', 30, 10.0),
    ('R7', 'キュウリ', 'PFOA', 30, '10', 30, 6.0),
    ('R7', 'ナス', 'PFOA', 30, '10', 30, 5.0),
    ('R7', 'リンゴ', 'PFOA', 30, '10', 30, 5.2),
    ('R7', 'ミカン', 'PFOA', 30, '10', 20, 10.0),
    ('R7', '牛肉', 'PFOA', 90, '10', 90, 5.0),
    ('R7', '豚肉', 'PFOA', 90, '10', 60, 11.0),
    ('R7', '鶏肉', 'PFOA', 90, '10', 89, 5.4),
    ('R7', '鶏卵', 'PFOA', 90, '10', 58, 14.0),
    ('R7', '牛乳', 'PFOA', 90, '10', 90, 5.0),
    ('R7', 'マサバ', 'PFOA', 30, '20', 14, 32.0),
    ('R7', 'マダイ', 'PFOA', 30, '20', 30, 10.0),
    ('R7', 'ギンザケ', 'PFOA', 30, '20', 29, 14.0),
    ('R7', 'クロマグロ', 'PFOA', 30, '20', 30, 10.0),
    ('R7', 'ブリ', 'PFOA', 30, '20', 30, 10.0),
    ('R7', 'ニジマス', 'PFOA', 30, '20', 26, 15.0),
    ('R7', 'マゴイ', 'PFOA', 30, '20', 30, 12.0),
    ('R7', 'アユ', 'PFOA', 75, '20', 32, 150.0),
    ('R7', 'アユ（特異値除く）', 'PFOA', 72, '20', 32, 49.0),
    ('R7', 'ホタテガイ', 'PFOA', 30, '20', 19, 22.0),
    ('R7', 'マガキ', 'PFOA', 30, '20', 15, 26.0),
    ('R7', 'ワカメ加工品', 'PFOA', 30, '20', 1, 51.0),
    ('R7', '小麦', 'PFHxS', 30, '15', 30, 5.0),
    ('R7', '大豆', 'PFHxS', 30, '15', 30, 5.0),
    ('R7', 'ダイコン', 'PFHxS', 30, '20', 30, 10.0),
    ('R7', 'ニンジン', 'PFHxS', 30, '20', 30, 10.0),
    ('R7', 'サトイモ', 'PFHxS', 30, '15', 30, 5.0),
    ('R7', 'ホウレンソウ', 'PFHxS', 30, '20', 30, 10.0),
    ('R7', 'ハクサイ', 'PFHxS', 30, '15', 30, 5.0),
    ('R7', 'ブロッコリー', 'PFHxS', 30, '20', 30, 10.0),
    ('R7', 'タマネギ', 'PFHxS', 30, '20', 30, 10.0),
    ('R7', 'キュウリ', 'PFHxS', 30, '15', 30, 5.0),
    ('R7', 'ナス', 'PFHxS', 30, '15', 30, 5.0),
    ('R7', 'リンゴ', 'PFHxS', 30, '15', 30, 5.0),
    ('R7', 'ミカン', 'PFHxS', 30, '15', 30, 5.0),
    ('R7', '牛肉', 'PFHxS', 90, '15', 90, 10.0),
    ('R7', '豚肉', 'PFHxS', 90, '15', 88, 11.0),
    ('R7', '鶏肉', 'PFHxS', 90, '15', 90, 10.0),
    ('R7', '鶏卵', 'PFHxS', 90, '20', 87, 11.0),
    ('R7', '牛乳', 'PFHxS', 90, '15', 90, 5.0),
    ('R7', 'マサバ', 'PFHxS', 30, '20', 30, 11.0),
    ('R7', 'マダイ', 'PFHxS', 30, '15', 30, 10.0),
    ('R7', 'ギンザケ', 'PFHxS', 30, '20', 30, 10.0),
    ('R7', 'クロマグロ', 'PFHxS', 30, '15', 30, 10.0),
    ('R7', 'ブリ', 'PFHxS', 30, '15', 30, 10.0),
    ('R7', 'ニジマス', 'PFHxS', 30, '20', 30, 10.0),
    ('R7', 'マゴイ', 'PFHxS', 30, '15', 29, 10.0),
    ('R7', 'アユ', 'PFHxS', 75, '20', 69, 14.0),
    ('R7', 'ホタテガイ', 'PFHxS', 30, '20', 30, 10.0),
    ('R7', 'マガキ', 'PFHxS', 30, '15', 30, 10.0),
    ('R7', 'ワカメ加工品', 'PFHxS', 30, '20', 30, 10.0),
    ('R7', '小麦', 'PFNA', 30, '20', 30, 10.0),
    ('R7', '大豆', 'PFNA', 30, '20', 30, 10.0),
    ('R7', 'ダイコン', 'PFNA', 30, '20', 29, 11.0),
    ('R7', 'ニンジン', 'PFNA', 30, '20', 30, 10.0),
    ('R7', 'サトイモ', 'PFNA', 30, '15', 30, 10.0),
    ('R7', 'ホウレンソウ', 'PFNA', 30, '20', 29, 11.0),
    ('R7', 'ハクサイ', 'PFNA', 30, '15', 30, 10.0),
    ('R7', 'ブロッコリー', 'PFNA', 30, '20', 30, 11.0),
    ('R7', 'タマネギ', 'PFNA', 30, '20', 30, 11.0),
    ('R7', 'キュウリ', 'PFNA', 30, '15', 30, 10.0),
    ('R7', 'ナス', 'PFNA', 30, '15', 30, 10.0),
    ('R7', 'リンゴ', 'PFNA', 30, '15', 30, 10.0),
    ('R7', 'ミカン', 'PFNA', 30, '15', 30, 10.0),
    ('R7', '牛肉', 'PFNA', 90, '15', 88, 8.3),
    ('R7', '豚肉', 'PFNA', 90, '15', 86, 7.9),
    ('R7', '鶏肉', 'PFNA', 90, '15', 78, 8.8),
    ('R7', '鶏卵', 'PFNA', 90, '10', 46, 37.0),
    ('R7', '牛乳', 'PFNA', 90, '15', 90, 10.0),
    ('R7', 'マサバ', 'PFNA', 30, '20', 0, 89.0),
    ('R7', 'マダイ', 'PFNA', 30, '20', 30, 10.0),
    ('R7', 'ギンザケ', 'PFNA', 30, '20', 19, 20.0),
    ('R7', 'クロマグロ', 'PFNA', 30, '20', 18, 19.0),
    ('R7', 'ブリ', 'PFNA', 30, '20', 19, 21.0),
    ('R7', 'ニジマス', 'PFNA', 30, '20', 14, 25.0),
    ('R7', 'マゴイ', 'PFNA', 30, '20', 3, 89.0),
    ('R7', 'アユ', 'PFNA', 75, '20～40', 1, 1600.0),
    ('R7', 'アユ（特異値除く）', 'PFNA', 72, '20～40', 1, 250.0),
    ('R7', 'ホタテガイ', 'PFNA', 30, '20', 22, 21.0),
    ('R7', 'マガキ', 'PFNA', 30, '20', 22, 19.0),
    ('R7', 'ワカメ加工品', 'PFNA', 30, '20', 8, 42.0),
]
# mean for sweetfish including the outliers (R6+R7 combined, 75 samples), for information only
AYU_ALL = {"PFOS": 3600, "PFOA": 150, "PFNA": 1600}

# LOD / LOQ（ng/kg）：(PFOS, PFOA, PFHxS, PFNA)
LIM = {
    "R6 コメ": ((5, 5, 5, 10), (15, 10, 15, 20)),
    "R6 農産物": ((5, 5, 5, 10), (15, 10, 15, 15)),
    "R6 水産物": ((5, 10, 10, 10), (15, 20, 15, 20)),
    "R6 マイワシ": ((10, 10, 10, 10), (20, 20, 20, 20)),
    "小麦大豆": ((5, 5, 5, 10), (15, 10, 15, 20)),
    "農産物A": ((5, 5, 5, 10), (15, 10, 15, 15)),
    "農産物B": ((10, 10, 10, 10), (20, 20, 20, 20)),
    "畜肉": ((5, 5, 10, 5), (10, 10, 15, 15)),
    "鶏卵": ((10, 5, 10, 5), (20, 10, 20, 10)),
    "牛乳": ((10, 5, 5, 10), (20, 10, 15, 15)),
    "水産物A": ((10, 10, 10, 10), (20, 20, 20, 20)),
    "水産物B": ((5, 10, 10, 10), (15, 20, 15, 20)),
    "アユ": ((10, 6, 7, 10), (30, 20, 20, 40)),     # analysed by different laboratories in the two years: the smaller LOD and the larger LOQ are taken
}
def lim_key(y, item):
    if y == "R6":
        return {"コメ": "R6 コメ", "マイワシ": "R6 マイワシ"}.get(item, "R6 水産物" if item in ("マダラ", "カツオ", "アサリ") else "R6 農産物")
    if item.startswith("アユ"): return "アユ"
    if item in ("小麦", "大豆"): return "小麦大豆"
    if item in ("サトイモ", "ハクサイ", "キュウリ", "ナス", "リンゴ", "ミカン"): return "農産物A"
    if item in ("ダイコン", "ニンジン", "ホウレンソウ", "ブロッコリー", "タマネギ"): return "農産物B"
    if item in ("牛肉", "豚肉", "鶏肉"): return "畜肉"
    if item in ("鶏卵", "牛乳"): return item
    if item in ("マサバ", "ギンザケ", "ニジマス", "ホタテガイ", "ワカメ加工品"): return "水産物A"
    return "水産物B"   # マダイ、クロマグロ、ブリ、マゴイ、マガキ

# item (Japanese name as in the report) → English name, food_category, fbs_group
ITEM = {
    "コメ": ("Brown rice", "rice", "Rice and products"), "バレイショ": ("Potato", "root_tuber", "Starchy Roots"),
    "キャベツ": ("Cabbage", "vegetable", "Vegetables"), "トマト": ("Tomato", "vegetable", "Vegetables"),
    "小麦": ("Wheat grain", "cereal_grain", "Wheat and products"), "大豆": ("Soybean", "legume", "Pulses"),
    "ダイコン": ("Japanese radish", "vegetable", "Vegetables"), "ニンジン": ("Carrot", "vegetable", "Vegetables"),
    "サトイモ": ("Taro", "root_tuber", "Starchy Roots"), "ホウレンソウ": ("Spinach", "vegetable", "Vegetables"),
    "ハクサイ": ("Chinese cabbage", "vegetable", "Vegetables"), "ブロッコリー": ("Broccoli", "vegetable", "Vegetables"),
    "タマネギ": ("Onion", "vegetable", "Vegetables"), "キュウリ": ("Cucumber", "vegetable", "Vegetables"),
    "ナス": ("Eggplant", "vegetable", "Vegetables"), "リンゴ": ("Apple", "fruit", "Fruits - Excluding Wine"),
    "ミカン": ("Satsuma mandarin", "fruit", "Fruits - Excluding Wine"),
    "牛肉": ("Beef", "beef", "Bovine Meat"), "豚肉": ("Pork", "pork", "Pigmeat"), "鶏肉": ("Chicken", "poultry_meat", "Poultry Meat"),
    "鶏卵": ("Hen egg", "egg", "Eggs"), "牛乳": ("Cow milk", "milk", "Milk - Excluding Butter"),
    "マイワシ": ("Japanese sardine", "fish", "Pelagic Fish"), "マダラ": ("Pacific cod", "fish", "Demersal Fish"),
    "カツオ": ("Skipjack tuna", "fish", "Pelagic Fish"), "アサリ": ("Manila clam", "mollusc", "Molluscs, Other"),
    "マサバ": ("Chub mackerel", "fish", "Pelagic Fish"), "マダイ": ("Red seabream", "fish", "Demersal Fish"),
    "ギンザケ": ("Coho salmon", "fish", "Freshwater Fish"), "クロマグロ": ("Pacific bluefin tuna", "fish", "Pelagic Fish"),
    "ブリ": ("Japanese amberjack (yellowtail)", "fish", "Pelagic Fish"), "ニジマス": ("Rainbow trout", "fish", "Freshwater Fish"),
    "マゴイ": ("Common carp", "fish", "Freshwater Fish"), "アユ": ("Ayu sweetfish", "fish", "Freshwater Fish"),
    "ホタテガイ": ("Japanese scallop", "mollusc", "Molluscs, Other"), "マガキ": ("Pacific oyster", "mollusc", "Molluscs, Other"),
    "ワカメ加工品": ("Wakame seaweed, processed", "seaweed", "Aquatic Plants"),
}
CI = {"PFOS": 0, "PFOA": 1, "PFHxS": 2, "PFNA": 3}
AYU_EXCL_USED = {"PFOS", "PFOA", "PFNA"}

rows = []
for y, item, comp, n, loq_txt, n_lt, mean in DATA:
    base = item.replace("（特異値除く）", "")
    if base == "アユ" and ((comp in AYU_EXCL_USED) != item.endswith("（特異値除く）")):
        continue
    lod, loq = (v[CI[comp]] for v in LIM[lim_key(y, base)])
    total = mean * n
    if n_lt == n:
        lb, lo, hi = 0.0, 0.0, 0.0
    else:
        lo = max(0.0, (total - n_lt * loq) / n); hi = max(0.0, (total - n_lt * lod) / n); lb = (lo + hi) / 2
    en, cat, fbs = ITEM[base]
    combined = y == "R7" and base in ("牛肉", "豚肉", "鶏肉", "鶏卵", "牛乳", "アユ")
    note = (f"{'R7 Table ' if y == 'R7' else 'R6 Table '}{CI[comp] + 1}; n={n}, below LOQ {n_lt}, mean {mean} ng/kg (<LOD→LOD, <LOQ→LOQ, = UB); "
            f"LB range {lo / 1000:.4f}–{hi / 1000:.4f} ng/g, midpoint taken")
    if base == "アユ" and comp in AYU_EXCL_USED:
        note += f"; 3 outlying high values removed (mean including them {AYU_ALL[comp]} ng/kg)"
    rows.append({"dataset_id": "D06", "source": "MAFF Japan: PFAS in domestic agricultural, livestock and fishery products (FY2024–FY2025)",
                 "source_detail": note, "iso3": "JPN", "country_std": "Japan",
                 "year_start": 2024 if (y == "R6" or combined) else 2025, "year_end": 2024 if y == "R6" else 2025,
                 "food_name_original": f"{en} ({base})", "food_category": cat, "n_samples": n, "n_detected": n - n_lt,
                 "detection_freq_pct": round((n - n_lt) / n * 100, 1), "compound": comp, "statistic": "mean",
                 "value_LB_ng_g": round(lb / 1000, 6), "value_MB_ng_g": round((lb + mean) / 2000, 6), "value_UB_ng_g": round(mean / 1000, 6),
                 "lod_ng_g": lod / 1000, "sample_source": "retail_market", "sampling_strategy": "national survey of domestic products (retail/wholesale)",
                 "fbs_group": fbs, "tissue": "edible_portion", "processing": "processed" if "加工" in base else "raw",
                 "origin_iso3": "JPN"})
# D07 FY Reiwa 3–4 fishery products (LB/UB given directly in the report, µg/kg = ng/g)
for comp, lod, loq, n_lt, lb, ub in [("PFOS", 0.010, 0.020, 4, 0.468, 0.469), ("PFOA", 0.020, 0.040, 76, 0.005, 0.043)]:
    rows.append({"dataset_id": "D07", "source": "MAFF Japan: PFOS and PFOA in fishery products FY2021–FY2022 (published 2023-11)",
                 "source_detail": "report Table (3)(1): 80 samples, mean LB/UB given in the source; mixture of horse mackerel, yellowtail, flounder, eel, red sea bream and oyster",
                 "iso3": "JPN", "country_std": "Japan", "year_start": 2021, "year_end": 2022,
                 "food_name_original": "Fishery products, mixed (horse mackerel, yellowtail, flatfish, eel, red seabream, oyster)",
                 "food_category": "fish", "n_samples": 80, "n_detected": 80 - n_lt, "detection_freq_pct": round((80 - n_lt) / 80 * 100, 1),
                 "compound": comp, "statistic": "mean", "value_LB_ng_g": lb, "value_MB_ng_g": round((lb + ub) / 2, 6), "value_UB_ng_g": ub,
                 "lod_ng_g": lod, "sample_source": "retail_market", "sampling_strategy": "national survey of domestic products (retail/wholesale)",
                 "fbs_group": "Fish, Seafood (mixed)", "tissue": "edible_portion", "processing": "raw", "origin_iso3": "JPN"})
OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
n6 = sum(r["dataset_id"] == "D06" for r in rows)
assert n6 == 37 * 4, f"D06 should have 37 items × 4 PFAS = 148 rows, found {n6}"
print(f"  Japan MAFF: D06 37 items × 4 PFAS = {n6} rows, D07 mixed fishery products 2 rows → {OUT}")
