

##### >>> BEGIN Step1.R >>> #####

#!/usr/bin/env Rscript

################################################################################
# Step 1 (MERGED): Header Discovery + Selected-Column Ingestion (UKB Fibre–NMR)
# Scope: Header-only discovery + saving 'all_headers.rds' + minimal selected reads
#        (No modeling, no PCA extraction, no energy adjustment here)
################################################################################

suppressPackageStartupMessages({
  library(data.table)
})

# ------------------------------ PATHS & INIT ----------------------------------
ROOT_DIR <- getwd()  # setwd() to project root before running
RAW_DIR  <- file.path(ROOT_DIR, "01_raw_data")
INT_DIR  <- file.path(ROOT_DIR, "03_intermediate_data")
LOG_DIR  <- file.path(ROOT_DIR, "logs")

dir.create(INT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(LOG_DIR, showWarnings = FALSE, recursive = TRUE)

cat("\n")
cat("================================================================================\n")
cat("STEP 1 (MERGED): HEADER DISCOVERY + SELECTED-COLUMN INGESTION\n")
cat("================================================================================\n")
cat(sprintf("Execution Time: %s\n", Sys.time()))
cat(sprintf("Working Directory: %s\n", ROOT_DIR), "\n")

# ------------------------------ UTILITIES -------------------------------------
# File utils ---------------------------------------------------------------
guess_sep <- function(filepath, max_bytes = 1048576L) { # 1 MB
  ext <- tolower(tools::file_ext(filepath))
  if (ext %in% c("tsv")) return("tab")
  con <- file(filepath, open = "rb")
  on.exit(close(con), add = TRUE)
  raw <- readBin(con, what = "raw", n = max_bytes)
  if (length(raw) == 0L) return("comma")
  txt <- rawToChar(raw)
  first_line <- sub("\r?\n.*$", "", txt)
  n_comma <- length(gregexpr(",", first_line, fixed = TRUE)[[1]])
  n_tab   <- length(gregexpr("\t", first_line, fixed = TRUE)[[1]])
  n_semi  <- length(gregexpr(";", first_line, fixed = TRUE)[[1]])
  counts <- c(comma = n_comma, tab = n_tab, semicolon = n_semi)
  sep <- names(which.max(counts))
  if (is.na(sep) || counts[sep] <= 1) {
    if (ext %in% c("csv")) return("comma")
    return("comma")
  }
  return(sep)
}
sep_to_char <- function(sep_name) {
  if (sep_name == "tab") "\t"
  else if (sep_name == "semicolon") ";"
  else ","
}

# === Diet utils (food groups) — unified definitions START ======================
# e.g., inst("p26017", 0:4) -> c("p26017_i0","p26017_i1",...,"p26017_i4")
inst <- function(base, i = 0:4) sprintf("%s_i%s", base, i)

# Blacklist bases that are NOT food groups (totals/nutrients/energy parts/fibre/trans-fat)
# 注意：260xx 既包含 nutrients 也包含 food groups（以 Showcase Category 区分）。
# 这里通过“黑名单”仅排除 nutrients/totals/纤维/酒精汇总等，其余 p260/p261xx 均当作“食物组”候选。
FOODGROUP_BLACKLIST_BASES <- c(
  26000:26010,               # totals
  26011,26012,26013,26014,26015,26016,  # nutrients (carb/sugar/fatty acids…)
  26017,                     # fibre (exposure)
  26030,26031,26032,26037,26038,26052,  # alcohol/energy components + sodium
  26155                      # trans-fatty acids (nutrient)
)

# Return TRUE iff v is a p260/261 (base or instance) and NOT in the blacklist
is_foodgroup <- function(v){
  b <- as.integer(sub("^p","", sub("_i\\d+$","", v)))
  grepl("^p26(0|1)\\d{2}(_i[0-4])?$", v) && !is.na(b) && !(b %in% FOODGROUP_BLACKLIST_BASES)
}
# === Diet utils (food groups) — unified definitions END ========================


estimate_n_participants <- function(f) {
  # 1) 首选：系统行数（快；假定首行表头）
  wc_n <- tryCatch({
    out <- system2("wc", c("-l", shQuote(f)), stdout = TRUE)
    n <- suppressWarnings(as.integer(strsplit(trimws(out), "\\s+")[[1]][1]))
    if (is.na(n)) NA_integer_ else max(n - 1L, 0L)
  }, error = function(e) NA_integer_)
  if (!is.na(wc_n)) return(wc_n)
  
  # 2) 回退：无解码缓冲行计数（跨平台）
  con <- file(f, open = "rb"); on.exit(close(con), add = TRUE)
  total <- 0L
  repeat {
    chunk <- readLines(con, n = 100000L, warn = FALSE)
    if (!length(chunk)) break
    total <- total + length(chunk)
  }
  max(total - 1L, 0L)
}

# Variable-name helpers ----------------------------------------------------
arr  <- function(base, i, a) sprintf("%s_i%s_a%s", base, i, a)       # e.g., arr("p102",0:3,0:1)

# Parse p-variables to field/instance/array (matches old Step1 behavior) ---
parse_var <- function(v) {
  m <- regexec("^([a-zA-Z]+\\d+)(?:_i(\\d+))?(?:_a(\\d+))?$", v)
  r <- regmatches(v, m)[[1]]
  if (length(r) == 0) return(data.table(var = v, field_id = NA_character_, instance = NA_integer_, array = NA_integer_))
  data.table(
    var      = v,
    field_id = r[2],
    instance = ifelse(nchar(r[3]) > 0, as.integer(r[3]), NA_integer_),
    array    = ifelse(nchar(r[4]) > 0, as.integer(r[4]), NA_integer_)
  )
}

# fread selecting whitelist columns (quietly ignores missing cols) ---------
fread_select <- function(path, select_cols, show_progress = FALSE) {
  hdr <- names(fread(path, nrows = 0, showProgress = FALSE))
  sel <- unique(c("eid", intersect(select_cols, hdr)))
  if (!length(sel)) return(data.table())
  fread(path, select = sel, showProgress = show_progress, encoding = "UTF-8", na.strings = c("", "NA"))
}

# ---------------------- FILE CONSTANTS & READ SWITCHES -------------------------
READ_ACCEL_TIMESERIES <- FALSE  # avoid huge IO by default

FILE_NMR_QC   <- file.path(RAW_DIR, "NMR metabolomics QC indicators.csv")
FILE_NMR      <- file.path(RAW_DIR, "NMR metabolomics.csv")
FILE_SMOK     <- file.path(RAW_DIR, "p20116.csv")
FILE_SHEET1   <- file.path(RAW_DIR, "Sheet1.csv")
FILE_SHEET2   <- file.path(RAW_DIR, "Sheet2.csv")
FILE_ACCEL_TS <- file.path(RAW_DIR, "Physical_activity_measurement.csv")

# ---- NEW: discovery policy to avoid redundancy ----
# FALSE: only process the registry (known files) — lean & deterministic
# TRUE : scan all CSV/TSV under 01_raw_data — diagnostic & exploratory
DISCOVERY_MODE <- FALSE
REGISTRY_FILES <- c(FILE_SHEET1, FILE_SHEET2, FILE_SMOK, FILE_NMR_QC, FILE_NMR, FILE_ACCEL_TS)

# --------------------------- VARIABLE WHITELISTS -------------------------------
# Centralized at the top for easy editing

# ---- Field families (constants for maintainability) ----
FOOD_GROUP_FIELDS <- c(26089,26090,26095,26096,26098,26099,26101,26102,26103,26105,
                       26107,26109,26113,26114,26115,26122,26123,26124,26125,26126,
                       26127,26131,26133,26136,26137,26138,26141,26143,26145,26146,
                       26147,26150,26064,26065,26067,26071,26073,26074,26076,26077)  # --- 新增：将下列 p2606x/71/73/74/76/77 作为“食物组/饮料组”并入 FOOD_GROUP_FIELDS ---


WEBQ_100K_FIELDS <- c(100020,100026,100160,100170,100180,100190,100210,100220,100240,
                      100390,100520,100770,100800,100810,100820,100840,100850,100880,
                      100920,101250,101260,102420,102440,102450,102710,102720,102730,
                      102740,102780,103160,103190,103250,103260,103270,103280,103290,
                      103980,104000,104010,104060,104090,104380,104430,104440,104470,
                      104590,104670)
BIOCHEM_FIELDS   <- c(30600,30610,30620,30630,30640,30650,30660,30670,30680,30690,
                      30700,30710,30720,30730,30740,30750,30760,30770,30780,30790,
                      30800,30840,30850,30860,30870,30880,30890)

smok_cols <- c("p20116", "p20116_i0")

# Sheet1: demographics, anthropometrics, IPAQ, sedentary, etc.
sheet1_cols <- unique(c(
  # Anthropometry (incl. arrays a0/a1 where applicable)
  inst("p48",  0:3), inst("p49",  0:3), inst("p50",  0:3),
  c(arr("p102", 0:3, 0:1)), c(arr("p4079",0:3, 0:1)), c(arr("p4080",0:3, 0:1)),
  # IPAQ (days + minutes), sedentary items
  inst("p864", 0:3), inst("p874", 0:3),
  inst("p884", 0:3), inst("p894", 0:3),
  inst("p904", 0:3), inst("p914", 0:3),
  inst("p943", 0:3), inst("p971", 0:3), inst("p981", 0:3),
  inst("p991", 0:3), inst("p1001",0:3), inst("p1011",0:3), inst("p1021",0:3),
  inst("p2624",0:3), inst("p2634",0:3), inst("p3637",0:3), inst("p3647",0:3),
  inst("p1070",0:3), inst("p1080",0:3), inst("p1090",0:3), inst("p924", 0:3),
  # Diet frequency/types
  inst("p1289",0:3), inst("p1299",0:3), inst("p1309",0:3), inst("p1319",0:3),
  inst("p1329",0:3), inst("p1349",0:3), inst("p1359",0:3), inst("p1369",0:3),
  inst("p1389",0:3), inst("p1408",0:3), inst("p1428",0:3), inst("p1438",0:3),
  inst("p1448",0:3), inst("p1458",0:3), inst("p1468",0:3), inst("p1478",0:3),
  inst("p1488",0:3), inst("p1498",0:3), inst("p1508",0:3), inst("p1528",0:3),
  inst("p1538",0:3), inst("p1548",0:3), inst("p1558",0:3), inst("p1588",0:3),
  # Diabetes/HBP, family history, home density
  inst("p2443",0:3), inst("p2966",0:3),
  inst("p20107",0:3), inst("p20110",0:3), inst("p20111",0:3),
  "p20118_i0",
  # BMI/weight/age
  inst("p21001",0:3), inst("p21002",0:3), inst("p21003",0:3),
  inst("p23098",0:3), inst("p23099",0:3), inst("p23104",0:3),
  # Transport
  inst("p6162",0:3), inst("p6164",0:3),
  # Reason for skipping weight (redundant but harmless)
  inst("p20041",0:0)
))

# Sheet2: demographics, sleep/chronotype, work/commute, IPAQ summary, WebQ nutrients & groups
sheet2_cols <- unique(c(
  # Demographics / sleep / naps
  "p31", "p34", "p52",
  inst("p757", 0:3), inst("p767", 0:3), inst("p1050",0:3), inst("p1060",0:3),
  inst("p1160",0:3), inst("p1180",0:3), inst("p1190",0:3),
  # Commute
  inst("p6143",0:3),
  # IPAQ summary
  inst("p22032",0:3), inst("p22033",0:3), inst("p22034",0:3), inst("p22035",0:3),
  inst("p22036",0:3), inst("p22037",0:3), inst("p22038",0:3), inst("p22039",0:3), inst("p22040",0:3),
  # WebQ quality / special diets / supplements / cooking oil
  "p20077",
  inst("p20084",0:4), inst("p20085",0:4), inst("p20086",0:4), inst("p20090",0:4),
  # Alcohol (touchscreen)
  "p20414", "p29091", "p29092",
  # WebQ nutrients（能量/宏量/脂肪酸/糖/淀粉/胆固醇/矿物质/胡萝卜素，含 fibre 与 energy 的 i0–i4）
  unlist(lapply(
    c(26000,26001,26002,26003,26004,26005,26006,26007,26008,26009,26010,
      26011,26012,26013,26014,26015,26016,26017,26030,26031,26032,26037,
      26038,26052
    ),
    function(x) inst(paste0("p",x), 0:4)
  )),
  
  # WebQ food groups（食物/饮料组；包括 table sugars, allium, beer & cider, 面包/谷物等）
  # 方案B：已把 26064/65/67/71/73/74/76/77 并入 FOOD_GROUP_FIELDS，
  # 故此处不再显式枚举，统一从 FOOD_GROUP_FIELDS 生成实例列：
  unlist(lapply(FOOD_GROUP_FIELDS, function(x) inst(paste0("p",x), 0:4))),
  
  # 其他（不重叠）
  unlist(lapply(WEBQ_100K_FIELDS, function(x) inst(paste0("p",x), 0:4))),
  unlist(lapply(BIOCHEM_FIELDS,   function(x) inst(paste0("p",x), 0:1))),
  
  # Birth country / health scores
  inst("p1647",0:2), "p26413", "p26420", "p26430",
  # Important ICD first report dates (no instance)
  as.character(paste0("p", c(130706,130708,130710,130712,130714,130766,130768,
                             130770,130772,130774,130776,130778,130780,130782,
                             130784,130786,130792,130798,130800)))
))

# ---------------------------- SECTION 1: DISCOVERY ------------------------------
cat("\nSECTION 1: FILE DISCOVERY\n")
cat(strrep("-", 79), "\n", sep = "")

stopifnot(dir.exists(RAW_DIR))
data_files <- if (isTRUE(DISCOVERY_MODE)) {
  list.files(RAW_DIR, pattern = "\\.(csv|tsv)$",
             full.names = TRUE, ignore.case = TRUE)
} else {
  unique(normalizePath(Filter(file.exists, REGISTRY_FILES), winslash = "/", mustWork = FALSE))
}
cat(sprintf("Mode: %s | Files counted: %d\n\n",
            ifelse(DISCOVERY_MODE, "DISCOVERY (scan all .csv/.tsv)", "REGISTRY (whitelist only)"),
            length(data_files)))
if (length(data_files) == 0L) stop("No CSV/TSV files found in 01_raw_data/.")

for (i in seq_along(data_files)) {
  info <- file.info(data_files[i])
  cat(sprintf("  [%d] %s (%.2f MB)\n",
              i, basename(data_files[i]), info$size / 1024^2))
}

# ------------------------ SECTION 2: HEADER EXTRACTION -------------------------
cat("\nSECTION 2: HEADER EXTRACTION\n")
cat(strrep("-", 79), "\n", sep = "")

all_headers <- list()
extraction_summary <- data.table(
  file = character(),
  sep  = character(),
  n_columns = integer(),
  n_participants = integer(),
  has_eid = logical(),
  notes = character()
)

for (f in data_files) {
  file_name <- basename(f)
  sep_name  <- guess_sep(f)
  sep_char  <- sep_to_char(sep_name)
  dt0 <- tryCatch(
    suppressWarnings(fread(f, nrows = 0L, sep = sep_char, showProgress = FALSE)),
    error = function(e) data.table()
  )
  cols <- names(dt0); if (is.null(cols)) cols <- character(0)
  has_eid <- "eid" %in% cols
  ncols   <- length(cols)
  n_part  <- estimate_n_participants(f)
  note_vec <- character(0)
  if (grepl("^NMR metabolomics(.*)\\.csv$", file_name, ignore.case = TRUE)) {
    nmr_cols <- grep("^p23[4-6]", cols, value = TRUE)
    base_ids <- unique(gsub("_i\\d+(_a\\d+)?$", "", nmr_cols))
    note_vec <- c(note_vec, sprintf("NMR metabolite cols=%d; unique base IDs=%d", length(nmr_cols), length(base_ids)))
  }
  if (grepl("^Sheet2\\.csv$", file_name, ignore.case = TRUE)) {
    fib_cols <- grep("^p26017(_i\\d+)?$", cols, value = TRUE)
    eng_cols <- grep("^p26002(_i\\d+)?$", cols, value = TRUE)
    if (length(fib_cols)) note_vec <- c(note_vec, sprintf("Fibre=%d", length(fib_cols)))
    if (length(eng_cols)) note_vec <- c(note_vec, sprintf("Energy=%d", length(eng_cols)))
  }
  extraction_summary <- rbind(
    extraction_summary,
    data.table(
      file = file_name,
      sep  = sep_name,
      n_columns = ncols,
      n_participants = n_part,
      has_eid = has_eid,
      notes = if (length(note_vec)) paste(note_vec, collapse = " | ") else ""
    ),
    fill = TRUE
  )
  all_headers[[file_name]] <- cols
  # Console echo
  cat(sprintf("\nProcessing: %s\n", file_name))
  cat(sprintf("  - Separator guessed: %s\n", sep_name))
  cat(sprintf("  - Columns: %d\n", ncols))
  cat(sprintf("  - Has 'eid' column: %s\n", ifelse(has_eid, "Yes", "No")))
  cat(sprintf("  - Estimated participants: %s\n", ifelse(is.na(n_part), "NA", n_part)))
}
fwrite(extraction_summary, file.path(INT_DIR, "step1_file_summary.csv"))

# NEW (from Step1.txt): save RDS for Step2
saveRDS(all_headers, file.path(INT_DIR, "all_headers.rds"))
cat("  - Saved: all_headers.rds\n")

# ==== Auto-discover WebQ food-group columns (p260/261xx_i0~i4) ====

# 允许你“手动增补/删减”的开关（以后只改这两行即可）
FG_INCLUDE_BASES <- c()       # 例：c(26105, 26148)  # 强制加入这些base
FG_EXCLUDE_BASES <- c()       # 例：c(26124, 26136)  # 强制排除这些base

all_cols <- unique(unlist(all_headers, use.names = FALSE))

# 1) 根据表头发现实际存在的 p260/261 组（i0~i4）
fg_cols_all   <- grep("^p26(0|1)\\d{2}_i[0-4]$", all_cols, value = TRUE)
fg_bases_all  <- unique(sub("_i[0-4]$", "", fg_cols_all))  # e.g., "p26074"
fg_bases_num  <- as.integer(sub("^p", "", fg_bases_all))

# 2) 过滤掉“营养素/总量”黑名单（仅保留“食物组”）
keep_mask     <- !(fg_bases_num %in% FOODGROUP_BLACKLIST_BASES)
fg_bases_keep <- fg_bases_all[keep_mask]

# 3) 应用人工 override
if (length(FG_INCLUDE_BASES)) {
  fg_bases_keep <- unique(c(fg_bases_keep, paste0("p", FG_INCLUDE_BASES)))
}
if (length(FG_EXCLUDE_BASES)) {
  drop <- paste0("p", FG_EXCLUDE_BASES)
  fg_bases_keep <- setdiff(fg_bases_keep, drop)
}

# 4) 生成最终要读取的实例列（只添加“真实存在”的列，避免警告）
fg_cols_present <- unlist(lapply(fg_bases_keep, function(b) {
  hits <- intersect(inst(b, 0:4), all_cols)
  hits
}))

# 5) 合并进 sheet2_cols（保留你原有的手工seed，保证“看得见可编辑”）
sheet2_cols <- unique(c(sheet2_cols, fg_cols_present))

# 6) 审计导出：本批次“已发现且纳入”的食物组（base 与实例列）
fg_audit <- data.table(
  foodgroup_base = fg_bases_keep,
  instances      = vapply(fg_bases_keep, function(b){
    paste(intersect(inst(b,0:4), all_cols), collapse=";")
  }, FUN.VALUE = character(1))
)
fwrite(fg_audit, file.path(INT_DIR, "diet_foodgroups_present.csv"))


# ----------------- SECTION 2.1: SELECTED-COLUMN INGESTION (TRIMMED) -----------
cat("\nSECTION 2.1: SELECTED-COLUMN INGESTION (trimmed: skip NMR/Smoking/Sheet1 caches)\n")
cat(strrep("-", 79), "\n", sep = "")


# 2.1.6 Accelerometer time-series (optional, huge — kept as-is)
if (isTRUE(READ_ACCEL_TIMESERIES) && file.exists(FILE_ACCEL_TS)) {
  dt_acc <- fread(FILE_ACCEL_TS, showProgress = FALSE, encoding = "UTF-8", na.strings = c("", "NA"))
  setkeyv(dt_acc, "eid")
  fwrite(dt_acc, file.path(INT_DIR, "step1_accel_timeseries_full.csv.gz"))
  cat("  - Saved: step1_accel_timeseries_full.csv.gz [", nrow(dt_acc), " x ", ncol(dt_acc), "]\n", sep = "")
} else {
  cat("  - Skipped accelerometer time-series ingestion (READ_ACCEL_TIMESERIES = FALSE or file missing)\n")
}

# ------------------ SECTION 3: CRITICAL VARIABLE VERIFICATION ------------------
cat("\nSECTION 3: CRITICAL VARIABLE VERIFICATION\n")
cat(strrep("-", 79), "\n", sep = "")

all_cols <- unique(unlist(all_headers, use.names = FALSE))
cat(sprintf("Total unique column names across all files: %d\n\n", length(all_cols)))

grep_values <- function(pattern, x) grep(pattern, x, value = TRUE)

crit <- list(
  "Exposure - Primary (Fibre p26017)" = "^p26017(_i\\d+)?$",
  "Exposure - Energy (p26002)"        = "^p26002(_i\\d+)?$",
  "Covariate - Sex (p31)"             = "^p31(_i\\d+)?$",
  "Covariate - Age (p21003)"          = "^p21003(_i\\d+)?$",
  "Covariate - BMI (p21001)"          = "^p21001(_i\\d+)?$",
  "Outcome - NMR (p234xx-236xx)"      = "^p23[4-6]\\d+(_i\\d+)?(_a\\d+)?$"
)

cat("Critical Variables Status:\n")
for (nm in names(crit)) {
  pats <- grep_values(crit[[nm]], all_cols)
  if (length(pats)) {
    show <- paste(head(pats, 5L), collapse = ", ")
    cat(sprintf("  [\u2713] %s\n      Found columns (showing up to 5): %s\n", nm, show))
  } else {
    cat(sprintf("  [\u2717] %s -- NOT FOUND\n", nm))
  }
}

# --------------- SECTION 4: MULTI-INSTANCE VARIABLE ANALYSIS -------------------
cat("\nSECTION 4: MULTI-INSTANCE VARIABLE ANALYSIS\n")
cat(strrep("-", 79), "\n", sep = "")

instance_map <- rbindlist(lapply(names(all_headers), function(fn) {
  cols <- all_headers[[fn]]
  dt   <- rbindlist(lapply(cols, parse_var), use.names = TRUE, fill = TRUE)
  dt[, source_file := fn]
  dt
}), use.names = TRUE, fill = TRUE)

safe_min_int <- function(x) {
  if (length(x) == 0L || all(is.na(x))) return(NA_integer_)
  as.integer(min(x, na.rm = TRUE))
}
safe_max_int <- function(x) {
  if (length(x) == 0L || all(is.na(x))) return(NA_integer_)
  as.integer(max(x, na.rm = TRUE))
}

if (nrow(instance_map)) {
  fwrite(instance_map, file.path(INT_DIR, "instance_map.csv"))
  cov_sum <- instance_map[!is.na(field_id), .(
    n_vars      = .N,
    n_instances = data.table::uniqueN(instance[!is.na(instance)]),
    inst_min    = safe_min_int(instance),
    inst_max    = safe_max_int(instance),
    has_array   = any(!is.na(array))
  ), by = .(field_id)]
  setorder(cov_sum, field_id)
  fwrite(cov_sum, file.path(INT_DIR, "instance_coverage_summary.csv"))
  cat("  - Saved instance_map.csv and instance_coverage_summary.csv\n")
}

# --------------- SECTION 5: QUESTIONNAIRE-BASED PA & SEDENTARY -----------------
cat("\nSECTION 5: PHYSICAL ACTIVITY VARIABLES (Questionnaire focus)\n")
cat(strrep("-", 79), "\n", sep = "")
cat("  - Per analysis plan, questionnaire PA/SB as main; accelerometer kept for reference only.\n")

pa_defs <- list(
  "IPAQ total MET (p22040)"        = "^p22040(_i\\d+)?$",
  "Sedentary - TV (p1070)"         = "^p1070(_i\\d+)?$",
  "Sedentary - Computer (p1080)"   = "^p1080(_i\\d+)?$",
  "Sedentary - Driving (p1090)"    = "^p1090(_i\\d+)?$",
  "Walk days (p864)"               = "^p864(_i\\d+)?$",
  "Walk minutes (p874)"            = "^p874(_i\\d+)?$",
  "Moderate days (p884)"           = "^p884(_i\\d+)?$",
  "Moderate minutes (p894)"        = "^p894(_i\\d+)?$",
  "Vigorous days (p904)"           = "^p904(_i\\d+)?$",
  "Vigorous minutes (p914)"        = "^p914(_i\\d+)?$"
)
accel_defs <- list(
  "Overall acceleration (p90012/p90087)" = "^(p90012|p90087)(_i\\d+)?$",
  "MVPA proxy (examples p90019-90021)"   = "^p900(19|20|21)(_i\\d+)?$"
)

pa_counts <- rbindlist(lapply(names(pa_defs), function(k) {
  m <- grep(pa_defs[[k]], all_cols, value = TRUE)
  data.table(category = k, n_cols = length(m), sample_cols = paste(head(m, 5L), collapse = ", "))
}), fill = TRUE)
accel_counts <- rbindlist(lapply(names(accel_defs), function(k) {
  m <- grep(accel_defs[[k]], all_cols, value = TRUE)
  data.table(category = k, n_cols = length(m), sample_cols = paste(head(m, 5L), collapse = ", "))
}), fill = TRUE)

fwrite(pa_counts,     file.path(INT_DIR, "pa_questionnaire_field_counts.csv"))
fwrite(accel_counts,  file.path(INT_DIR, "accelerometer_field_counts.csv"))
cat("  - Saved pa_questionnaire_field_counts.csv & accelerometer_field_counts.csv\n")

# ------------------ SECTION 6: DIETARY VARIABLES (Oxford WebQ) -----------------
cat("\nSECTION 6: DIETARY VARIABLES (Oxford WebQ)\n")
cat(strrep("-", 79), "\n", sep = "")

# 1) 统计口径：p260 + p261 都数，且分开回显
diet_p260 <- grep("^p260", all_cols, value = TRUE)
diet_p261 <- grep("^p261", all_cols, value = TRUE)
diet_all  <- c(diet_p260, diet_p261)

diet_foodgroups <- Filter(is_foodgroup, grep("^p26(0|1)\\d{2}(_i\\d+)?$", all_cols, value = TRUE))

# 3) 回显与审计（仅打印/导出，不影响数据）

fwrite(data.table(var = diet_all),        file.path(INT_DIR, "candidate_dietary_fields.csv"))
fwrite(data.table(var = diet_foodgroups), file.path(INT_DIR, "candidate_foodgroup_fields.csv"))


cat(sprintf("  - Dietary variables: p260=%d, p261=%d, total=%d\n",
            length(diet_p260), length(diet_p261), length(diet_all)))
cat(sprintf("  - Food-group candidates (exclude nutrients/totals): %d\n",
            length(diet_foodgroups)))

# 纤维 & 能量（保持原有逻辑）
diet_fibre  <- grep("^p26017(_i\\d+)?$", all_cols, value = TRUE)
diet_energy <- grep("^p26002(_i\\d+)?$", all_cols, value = TRUE)
cat(sprintf("  - Fibre (p26017*) found: %d | Energy (p26002*) found: %d\n",
            length(diet_fibre), length(diet_energy)))


# ------------------ SECTION 7: COVARIATE PRESENCE CHECK ------------------------
cov_defs <- data.table(
  name    = c("Sex", "Age", "BMI", "Alcohol frequency", "Smoking (p20116.csv)"),
  pattern = c("^p31$",
              "^p21003(_i\\d+)?$",
              "^p21001(_i\\d+)?$",
              "^p1558(_i\\d+)?$",
              "^p20116(_i\\d+)?$")
)
cov_check <- rbindlist(lapply(1:nrow(cov_defs), function(i) {
  nm <- cov_defs$name[i]; pat <- cov_defs$pattern[i]
  m  <- grep(pat, all_cols, value = TRUE)
  data.table(name = nm, present = length(m) > 0L, source = "Sheet1/Sheet2", found_cols = paste(head(m, 5L), collapse = ", "))
}), fill = TRUE)
fwrite(cov_check, file.path(INT_DIR, "covariate_presence.csv"))
cat("  - Saved covariate_presence.csv\n")

# ------------------ SECTION 8: SUMMARY + VALIDATION LOG ------------------------
logfile <- file.path(LOG_DIR, "step1_validation_report.txt")
sink(file = logfile, type = "output", split = FALSE)

cat(sprintf("[MODE] %s\n\n",
            ifelse(DISCOVERY_MODE, "DISCOVERY (scan all .csv/.tsv)",
                   "REGISTRY (whitelist only)")))


cat("STEP1 VALIDATION REPORT\n")
cat(strrep("=", 80), "\n")
cat(sprintf("Run Time: %s\n", Sys.time()))
cat(sprintf("Project Root: %s\n\n", ROOT_DIR))

cat("[FILES DISCOVERED]\n"); print(extraction_summary)

cat("\n[CRITICAL VARIABLES]\n")
for (nm in names(crit)) {
  pats <- grep_values(crit[[nm]], all_cols)
  cat(sprintf("- %s : %s\n", nm, ifelse(length(pats), "FOUND", "MISSING")))
}

cat("\n[QUESTIONNAIRE PA/SB — MAINLINE]\n"); if (exists("pa_counts")) print(pa_counts)
cat("\n[ACCELEROMETER (REFERENCE ONLY)]\n"); if (exists("accel_counts")) print(accel_counts)

cat("\n[DIETARY CANDIDATES]\n")
cat(sprintf("dietary (p260/p261) total=%d [p260=%d, p261=%d]; fibre=%d; energy=%d\n",
            length(diet_all), length(diet_p260), length(diet_p261), length(diet_fibre), length(diet_energy)))
cat(sprintf("food-group candidates (excl nutrients/totals)=%d\n", length(diet_foodgroups)))


cat("\n[COVARIATES PRESENCE]\n"); print(cov_check)

cat("\n[AUXILIARY FILES]\n")
cat(sprintf("Sheet1.csv                 : %s\n", ifelse(file.exists(FILE_SHEET1), FILE_SHEET1, "NOT FOUND")))
cat(sprintf("Sheet2.csv                 : %s\n", ifelse(file.exists(FILE_SHEET2), FILE_SHEET2, "NOT FOUND")))
cat(sprintf("NMR metabolomics.csv       : %s\n", ifelse(file.exists(FILE_NMR), FILE_NMR, "NOT FOUND")))
cat(sprintf("NMR metabolomics QC*.csv   : %s\n", ifelse(file.exists(FILE_NMR_QC), FILE_NMR_QC, "NOT FOUND")))
cat(sprintf("p20116.csv (smoking)       : %s\n", ifelse(file.exists(FILE_SMOK), FILE_SMOK, "NOT FOUND")))

cat(strrep("=", 80), "\n")
while (sink.number(type = "output") > 0) sink(type = "output")

cat("\n")
cat("================================================================================\n")
cat("STEP 1 COMPLETED SUCCESSFULLY\n")
cat("================================================================================\n\n")

# One-line run info
ver_info <- data.table(
  step           = "Step1",
  datetime       = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  root_dir       = ROOT_DIR,
  discovery_mode = ifelse(DISCOVERY_MODE, "DISCOVERY", "REGISTRY"),
  notes          = "Merged: header discovery + selected-column ingestion + all_headers.rds"
)

fwrite(ver_info, file.path(INT_DIR, "step1_run_info.csv")) 

##### <<< END Step1.R <<< #####


##### >>> BEGIN Step2.R >>> #####

################################################################################
# Step 2 (FINAL, robust): Variable Mapping, Units Harmonization & QC Rules
# Project: UKB_Fiber_PA_Study – Aim 2a mainline
# Notes:
# - Robust to Chinese/English column names in dictionaries
# - Does NOT merge QC policy codebook by field; saves it separately
# - Keeps Step1 outputs and file-naming contracts intact
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(stringi)
})

cat("\n", strrep("=", 80), "\n", sep = "")
cat("STEP 2 (FINAL, ROBUST): VARIABLE MAPPING, UNITS HARMONIZATION & QC RULES\n")
cat(strrep("=", 80), "\n", sep = "")
cat(sprintf("Execution Time : %s\n", Sys.time()))

# ------------------------------- PATHS -----------------------------------------
ROOT_DIR <- getwd()
RAW_DIR  <- file.path(ROOT_DIR, "01_raw_data")
INT_DIR  <- file.path(ROOT_DIR, "03_intermediate_data")
LOG_DIR  <- file.path(ROOT_DIR, "logs")
# 00_auxiliary 已弃用；将 AUX_DIR 直接指向 reference 以保证兼容
ref_DIR  <- file.path(RAW_DIR, "reference")
AUX_DIR  <- ref_DIR

dir.create(INT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(LOG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(AUX_DIR, showWarnings = FALSE, recursive = TRUE)

cat(sprintf("Working Dir   : %s\n\n", ROOT_DIR))

# ------------------------------- UTILS -----------------------------------------
find_first_file <- function(candidates) {
  for (f in candidates) if (!is.na(f) && file.exists(f)) return(f)
  return(NA_character_)
}

# more tolerant finder (we keep cost low)
recursive_find <- function(root, filename) {
  if (!dir.exists(root)) return(NA_character_)
  hits <- list.files(root, pattern = paste0("^", gsub("([.()^$|*+?{}\\[\\]\\\\])", "\\\\\\1", filename), "$"),
                     recursive = TRUE, full.names = TRUE, ignore.case = FALSE)
  if (length(hits)) hits[1] else NA_character_
}

# normalize for ASCII names; keeps Chinese untouched
.norm <- function(x) tolower(gsub("\\s+", "", x))
choose_col <- function(nms, candidates) {
  # candidates: vector of synonyms, may contain Chinese or English
  if (is.null(nms) || !length(nms)) return(NA_character_)
  # 1) exact match (original)
  for (c in candidates) {
    hit <- which(nms == c)
    if (length(hit)) return(nms[hit[1]])
  }
  # 2) exact match (normalized ASCII)
  nms_norm <- .norm(nms); cand_norm <- .norm(candidates)
  for (c in cand_norm) {
    hit <- which(nms_norm == c)
    if (length(hit)) return(nms[hit[1]])
  }
  # 3) substring (normalized)
  for (c in cand_norm) {
    hit <- which(grepl(c, nms_norm, fixed = TRUE))
    if (length(hit)) return(nms[hit[1]])
  }
  NA_character_
}

# parser: p26017, p26017_i0, p26017_i0_a1 (case-insensitive P)
parse_var <- function(v) {
  if (is.na(v)) return(data.table(field_id = NA_character_, instance = NA_integer_, array = NA_integer_))
  m <- regexec("^([pP]\\d+)(?:_i(\\d+))?(?:_a(\\d+))?$", v, perl = TRUE)
  r <- regmatches(v, m)[[1]]
  if (length(r) == 0) return(data.table(field_id = NA_character_, instance = NA_integer_, array = NA_integer_))
  fi <- r[[2]]
  ii <- ifelse(length(r) >= 3 && nzchar(r[[3]]), as.integer(r[[3]]), NA_integer_)
  aa <- ifelse(length(r) >= 4 && nzchar(r[[4]]), as.integer(r[[4]]), NA_integer_)
  data.table(field_id = tolower(fi), instance = ii, array = aa)
}

# Extended helper to enrich category hints used downstream for reporting
category_hint_of <- function(field_id) {
  if (is.na(field_id)) return("other")
  if (grepl("^p23[4-6]", field_id)) return("nmr_biomarker")    # Nightingale NMR panel
  if (grepl("^p23[7-9]", field_id)) return("nmr_qc")           # NEW: QC 237xx–239xx
  if (grepl("^p26(0|1)", field_id)) return("dietary")
  if (grepl("^p22040|^p(864|874|884|894|904|914)", field_id)) return("pa_questionnaire")
  if (grepl("^p10(70|80|90)", field_id)) return("sedentary")
  if (grepl("^p900\\d{2}", field_id))     return("pa_accelerometer")  # NEW: accelerometer (900xx)
  if (grepl("^p21(003|001|000)", field_id)) return("demographic")
  "other"
}

nzchar_or <- function(x, alt) ifelse(!is.na(x) & nzchar(x), x, alt)

# --------------------------- LOAD STEP1 ARTIFACTS -------------------------------
cat("SECTION 1: LOAD STEP 1 ARTIFACTS\n"); cat(strrep("-", 79), "\n", sep = "")

all_headers_rds <- file.path(INT_DIR, "all_headers.rds")
instance_map_csv <- file.path(INT_DIR, "instance_map.csv")
stopifnot(file.exists(all_headers_rds))

all_headers <- readRDS(all_headers_rds)

# Long table of headers
headers_long <- rbindlist(lapply(names(all_headers), function(fn) {
  vars <- all_headers[[fn]]
  if (is.null(vars) || !length(vars)) return(NULL)
  data.table(source_file = fn, var = vars)
}), use.names = TRUE, fill = TRUE)

# parse *before* any summary
parsed <- rbindlist(lapply(headers_long$var, parse_var), use.names = TRUE, fill = TRUE)
headers_long[, `:=`(field_id = parsed$field_id,
                    instance = parsed$instance,
                    array = parsed$array)]
headers_long[, field_id_num := suppressWarnings(as.integer(sub("^p", "", field_id)))]

setDT(headers_long)
setorderv(headers_long, c("field_id","instance","array","var"))

cat(sprintf("  - Header variables total : %d\n", nrow(headers_long)))
cat(sprintf("  - Unique field_id        : %d\n\n", data.table::uniqueN(headers_long$field_id)))

# ------------------------ LOCATE AUXILIARY DICTIONARIES -------------------------
cat("SECTION 2: LOCATE DICTIONARIES & QC FILES\n"); cat(strrep("-", 79), "\n", sep = "")

aux_ukb_index <- find_first_file(c(
  file.path(ref_DIR, "UKB_index_with_location.csv"),
  file.path(AUX_DIR, "UKB_index_with_location.csv"),
  file.path(RAW_DIR, "UKB_index_with_location.csv"),
  file.path(ROOT_DIR, "UKB_index_with_location.csv"),
  recursive_find(ROOT_DIR, "UKB_index_with_location.csv")
))
aux_nmr_map <- find_first_file(c(
  file.path(ref_DIR, "NMR_biomarker___pathway_mapping__authoritative_.csv"),
  file.path(AUX_DIR, "NMR_biomarker___pathway_mapping__authoritative_.csv"),
  file.path(RAW_DIR, "NMR_biomarker___pathway_mapping__authoritative_.csv"),
  recursive_find(ROOT_DIR, "NMR_biomarker___pathway_mapping__authoritative_.csv")
))
aux_nmr_units <- find_first_file(c(
  file.path(ref_DIR, "NMR_units_validated.csv"),
  file.path(AUX_DIR, "NMR_units_validated.csv"),
  file.path(RAW_DIR, "NMR_units_validated.csv"),
  recursive_find(ROOT_DIR, "NMR_units_validated.csv")
))
aux_qc_policy <- find_first_file(c(
  file.path(ref_DIR, "qc_policy_2310.csv"),
  file.path(AUX_DIR, "qc_policy_2310.csv"),
  file.path(RAW_DIR, "qc_policy_2310.csv"),
  recursive_find(ROOT_DIR, "qc_policy_2310.csv")
))

cat(sprintf("  - UKB_index_with_location : %s\n", ifelse(is.na(aux_ukb_index), "NOT FOUND", aux_ukb_index)))
cat(sprintf("  - NMR mapping             : %s\n", ifelse(is.na(aux_nmr_map),   "NOT FOUND", aux_nmr_map)))
cat(sprintf("  - NMR units               : %s\n", ifelse(is.na(aux_nmr_units), "NOT FOUND", aux_nmr_units)))
cat(sprintf("  - QC policy               : %s\n\n", ifelse(is.na(aux_qc_policy), "NOT FOUND", aux_qc_policy)))

# ---------------------------- READ DICTIONARIES ---------------------------------
cat("SECTION 3: READ & NORMALIZE DICTIONARIES\n"); cat(strrep("-", 79), "\n", sep = "")

read_csv_or_null <- function(f) {
  if (is.na(f)) return(NULL)
  tryCatch(
    suppressWarnings(fread(f, nThread = 1L, showProgress = FALSE)),
    error = function(e) { message("  ! Failed to read: ", f, " | ", e$message); NULL }
  )
}

# 3.1 UKB index (Chinese columns supported)
ukb_idx_raw <- read_csv_or_null(aux_ukb_index)
ukb_idx <- NULL
if (!is.null(ukb_idx_raw)) {
  setDT(ukb_idx_raw); setnames(ukb_idx_raw, names(ukb_idx_raw), names(ukb_idx_raw))
  nms <- names(ukb_idx_raw)
  
  col_var    <- choose_col(nms, c("变量ID", "VariableID", "variable", "var", "字段", "列名"))
  col_baseid <- choose_col(nms, c("一级ID", "FieldID", "fieldid", "field_id", "field", "baseid"))
  col_inst   <- choose_col(nms, c("实例(i)", "instance", "inst", "i"))
  col_array  <- choose_col(nms, c("数组(a)", "array", "a"))
  col_src    <- choose_col(nms, c("位置", "Source file", "Source", "File", "sourcefile", "source"))
  col_en     <- choose_col(nms, c("英文名称", "Biomarker (EN)", "name_en", "english", "label_en"))
  col_cn     <- choose_col(nms, c("中文名称", "Biomarker (CN)", "name_cn", "chinese", "label_cn"))
  
  # minimal required: var + base id
  if (is.na(col_var) || is.na(col_baseid)) {
    message("  ! UKB_index_with_location.csv does not expose mandatory columns [变量ID / 一级ID]. Continue without index hints.")
  } else {
    ukb_idx <- ukb_idx_raw[, .(
      var         = get(col_var),
      field_id    = paste0("p", get(col_baseid)),
      field_id_num= suppressWarnings(as.integer(get(col_baseid))),
      instance    = if (!is.na(col_inst))  suppressWarnings(as.integer(get(col_inst))) else NA_integer_,
      array       = if (!is.na(col_array)) suppressWarnings(as.integer(get(col_array))) else NA_integer_,
      source_hint = if (!is.na(col_src))   as.character(get(col_src)) else NA_character_,
      nice_name   = if (!is.na(col_en))    as.character(get(col_en)) else NA_character_,
      nice_name_cn= if (!is.na(col_cn))    as.character(get(col_cn)) else NA_character_
    )]
  }
} else {
  message("  ! UKB_index_with_location.csv not found — continue without name/unit hints.")
}

# 3.2 NMR mapping
nmr_map_raw <- read_csv_or_null(aux_nmr_map)
nmr_map <- NULL
if (!is.null(nmr_map_raw)) {
  setDT(nmr_map_raw); setnames(nmr_map_raw, tolower(names(nmr_map_raw)))
  nms <- names(nmr_map_raw)
  col_fid  <- choose_col(nms, c("fieldid","一级id","field_id","field"))
  col_ex   <- choose_col(nms, c("examplevar","变量id","variable","var"))
  col_en   <- choose_col(nms, c("biomarker(en)","英文名称","name_en"))
  col_cn   <- choose_col(nms, c("biomarker(cn)","中文名称","name_cn"))
  col_cat1 <- choose_col(nms, c("category(detail)","category_detail","detail"))
  col_cat2 <- choose_col(nms, c("category(top-level)","category_top-level","top","top_level"))
  col_src  <- choose_col(nms, c("sourcefile","source file","source","file"))
  
  if (!is.na(col_fid)) {
    nmr_map <- nmr_map_raw[, .(
      field_id_num = suppressWarnings(as.integer(get(col_fid))),
      example_var  = if (!is.na(col_ex))  as.character(get(col_ex)) else NA_character_,
      nmr_name_en  = if (!is.na(col_en))  as.character(get(col_en)) else NA_character_,
      nmr_name_cn  = if (!is.na(col_cn))  as.character(get(col_cn)) else NA_character_,
      nmr_cat_detail = if (!is.na(col_cat1)) as.character(get(col_cat1)) else NA_character_,
      nmr_cat_top    = if (!is.na(col_cat2)) as.character(get(col_cat2)) else NA_character_,
      nmr_source_hint= if (!is.na(col_src))  as.character(get(col_src)) else NA_character_
    )]
  } else {
    message("  ! NMR mapping lacks FieldID — skip NMR mapping.")
  }
} else {
  message("  ! NMR mapping not found — continue without NMR abbreviation/pathway.")
}

# 3.3 NMR units validated
nmr_units_raw <- read_csv_or_null(aux_nmr_units)
nmr_units <- NULL
if (!is.null(nmr_units_raw)) {
  setDT(nmr_units_raw); setnames(nmr_units_raw, tolower(names(nmr_units_raw)))
  nms <- names(nmr_units_raw)
  col_fid <- choose_col(nms, c("fieldid","一级id","field_id","field"))
  col_unit<- choose_col(nms, c("unit_final","unit","units"))
  if (!is.na(col_fid) && !is.na(col_unit)) {
    nmr_units <- nmr_units_raw[, .(
      field_id_num = suppressWarnings(as.integer(get(col_fid))),
      unit_final   = as.character(get(col_unit))
    )]
  } else {
    message("  ! NMR units: required columns not found — skip.")
  }
} else {
  message("  ! NMR units not found — unit flags will rely on heuristics.")
}

# 3.4 QC policy (codebook, do NOT merge by field)
qc_codebook <- read_csv_or_null(aux_qc_policy)
if (!is.null(qc_codebook)) {
  setDT(qc_codebook)
  fwrite(qc_codebook, file.path(INT_DIR, "qc_codebook.csv"))
  cat("  - Saved qc_codebook.csv (not merged by field)\n")
} else {
  message("  ! QC policy not found — Step4 will operate with default 'complete'.")
}

# ------------------------- BUILD FIELD MASTER DICTIONARY ------------------------
cat("\nSECTION 4: BUILD FIELD MASTER DICTIONARY\n"); cat(strrep("-", 79), "\n", sep = "")

field_master <- copy(headers_long)

# join UKB index by 'var' (exact header match)
if (!is.null(ukb_idx)) {
  field_master <- merge(field_master, unique(ukb_idx[, .(var, field_id_idx = field_id,
                                                         field_id_num_idx = field_id_num,
                                                         nice_name, nice_name_cn, source_hint)]),
                        by = "var", all.x = TRUE, sort = FALSE)
  # prefer parsed field_id; if missing, use index's field_id
  field_master[, field_id     := ifelse(is.na(field_id), field_id_idx, field_id)]
  field_master[, field_id_num := ifelse(is.na(field_id_num), field_id_num_idx, field_id_num)]
  field_master[, c("field_id_idx","field_id_num_idx") := NULL]
}

# join NMR mapping by numeric field_id
if (!is.null(nmr_map)) {
  field_master <- merge(field_master, nmr_map, by = "field_id_num", all.x = TRUE, sort = FALSE)
}

# join NMR units by numeric field_id
if (!is.null(nmr_units)) {
  field_master <- merge(field_master, nmr_units, by = "field_id_num", all.x = TRUE, sort = FALSE)
}

setorderv(field_master, c("source_file","field_id","instance","array","var"), na.last = TRUE)
# --- NEW: tag dietary food-groups discovered in Step1, and export a compact dictionary ---
fg_audit_file <- file.path(INT_DIR, "diet_foodgroups_present.csv")
fg_audit <- if (file.exists(fg_audit_file)) tryCatch(fread(fg_audit_file), error=function(e) NULL) else NULL
fg_bases_num <- if (!is.null(fg_audit)) as.integer(sub("^p","", fg_audit$foodgroup_base)) else integer(0)

# 统一回填分类提示（使用扩展版 category_hint_of）；确保在“补充开始”定义之后执行
field_master[, category_hint := vapply(field_id, category_hint_of, character(1))]

if (!is.null(fg_audit)) {
  # 仅对 p260/p261 类别（dietary）再标注“是否为食物组”
  field_master[, diet_is_foodgroup := (category_hint == "dietary" & field_id_num %in% fg_bases_num)]
  
  # 紧凑的“食物组字典”：每个 base 取一条代表（优先 instance 最小、array 最小）
  fg_dict <- unique(field_master[diet_is_foodgroup == TRUE,
                                 .(field_id, field_id_num, var, source_file, instance, array,
                                   nice_label = ifelse(nzchar(nice_name), nice_name, field_id))])
  
  setorderv(fg_dict, c("field_id_num","instance","array"), na.last = TRUE)
  fg_dict <- fg_dict[, .SD[1], by = .(field_id, field_id_num)]
  
  fwrite(fg_dict, file.path(INT_DIR, "diet_foodgroup_dictionary.csv"))
  
  # 搭配 Step1 审计：把实例覆盖也一并输出，便于审计与 PCA 变量集生成
  fg_audit_export <- merge(
    fg_audit[, .(field_id_num = as.integer(sub("^p","", foodgroup_base)), instances)],
    fg_dict[, .(field_id_num, nice_label)],
    by = "field_id_num", all.x = TRUE, sort = FALSE
  )
  fwrite(fg_audit_export, file.path(INT_DIR, "diet_foodgroup_instances.csv"))
}
# --------------------------- SUMMARIES & COVERAGE -------------------------------
cat("\nSECTION 5: COVERAGE & QUALITY SUMMARIES\n"); cat(strrep("-", 79), "\n", sep = "")

n_total      <- nrow(field_master)
n_with_field <- sum(!is.na(field_master$field_id))
n_with_names <- sum(!is.na(field_master$nice_name) | !is.na(field_master$nmr_name_en))
n_nmr        <- sum(field_master$category_hint == "nmr_biomarker", na.rm = TRUE)
qc_loaded    <- !is.null(qc_codebook)

cat(sprintf("  - Rows total          : %d\n", n_total))
cat(sprintf("  - With field_id       : %d\n", n_with_field))
cat(sprintf("  - With names (EN/CN)  : %d\n", n_with_names))
cat(sprintf("  - NMR biomarkers      : %d\n", n_nmr))
cat(sprintf("  - QC codebook loaded  : %s\n", ifelse(qc_loaded, "YES", "NO")))

# unmapped (non-NMR &没有名字提示的)
unmapped <- field_master[is.na(field_id) | (category_hint != "nmr_biomarker" & is.na(nice_name) & is.na(nmr_name_en))]
if (nrow(unmapped)) {
  fwrite(unique(unmapped[, .(source_file, var)]), file.path(INT_DIR, "unmapped_header_vars.csv"))
  cat(sprintf("  - Unmapped vars saved : %s\n", file.path(INT_DIR, "unmapped_header_vars.csv")))
}

# NMR dictionary (unique per field, from original sources)
nmr_dict_base <- unique(field_master[category_hint == "nmr_biomarker",
                                     .(field_id, field_id_num, example_var, # Keep example_var for potential downstream use
                                       nmr_name_en, nmr_name_cn, nmr_cat_detail, nmr_cat_top, unit_final)])
setorder(nmr_dict_base, field_id_num, na.last = TRUE)

# ===================== Merge metabolite_annotation.csv Info =====================
# Allow overriding the annotation dictionary path via environment variable;
# default to AUX_DIR to keep repository-relative layouts working.
env_dict_path <- Sys.getenv("METABOLITE_ANNOTATION_PATH", unset = NA_character_)
default_dict_path <- file.path(AUX_DIR, "metabolite_annotation.csv")
new_dict_path <- if (!is.na(env_dict_path) && nzchar(env_dict_path)) env_dict_path else default_dict_path
nmr_dict_enhanced <- copy(nmr_dict_base) # Start with the base dictionary

if (file.exists(new_dict_path)) {
  message("  Attempting to merge additional annotation info from: ", new_dict_path)
  meta_anno <- tryCatch({
    fread(new_dict_path, showProgress = FALSE)
  }, error = function(e) {
    warning("  Could not read metabolite_annotation.csv: ", e$message); NULL
  })
  
  if (!is.null(meta_anno) && nrow(meta_anno) > 0) {
    setDT(meta_anno)
    # Normalise to lowercase for consistent downstream matching
    setnames(meta_anno, old = names(meta_anno), new = tolower(names(meta_anno)), skip_absent = TRUE)
    
    # --- Rename potential conflicting 'unit' column immediately ---
    if ("unit" %in% names(meta_anno)) {
      setnames(meta_anno, "unit", "unit_from_new_dict")
      message("    Renamed 'unit' column from new annotation to 'unit_from_new_dict' to avoid conflicts.")
    }    
    # --- Define Keys and Target Columns ---
    merge_key_new <- "field_id"       # Numerical key in meta_anno (e.g., 23400)
    merge_key_base <- "field_id_num"  # Numerical key in nmr_dict_base (e.g., 23400)
    cols_to_add <- intersect(c("short_code", "label_short", "unit"), names(meta_anno)) 
    
    # --- Pre-computation Check ---
    can_merge <- TRUE
    if (!(merge_key_base %in% names(nmr_dict_base))) {
      warning(glue::glue("  Cannot merge: Base dictionary 'nmr_dict_base' is missing the key column '{merge_key_base}'."))
      can_merge <- FALSE
    }
    if (!(merge_key_new %in% names(meta_anno))) {
      warning(glue::glue("  Cannot merge: New annotation file is missing the key column '{merge_key_new}'."))
      can_merge <- FALSE
    }
    # Check if the essential columns 'short_code' and 'label_short' were found
    if (!all(c("short_code", "label_short") %in% cols_to_add)) {
      warning(glue::glue("  Cannot merge: Did not find both required 'short_code' and 'label_short' columns in the new annotation file. Found columns to add: {paste(cols_to_add, collapse=', ')}"))
      can_merge <- FALSE
    }
    
    if (can_merge) {
      # --- Prepare Subset for Merging ---
      cols_for_merge <- c(merge_key_new, cols_to_add)
      # Ensure key is integer if base key is integer, for robust matching
      if (is.integer(nmr_dict_base[[merge_key_base]])) {
        meta_anno[, (merge_key_new) := as.integer(get(merge_key_new))]
      }
      anno_subset <- unique(meta_anno[, ..cols_for_merge])
      
      # --- Perform Standard Left Join using merge() ---
      nmr_dict_merged <- merge(nmr_dict_base, anno_subset,
                               by.x = merge_key_base, by.y = merge_key_new,
                               all.x = TRUE, # Keep all rows from nmr_dict_base
                               sort = FALSE) # Keep original order if possible
      
      # --- Post-Merge Verification ---
      added_cols_check <- intersect(c("short_code", "label_short"), names(nmr_dict_merged)) # Check presence of essential columns
      all_added_cols <- intersect(cols_to_add, names(nmr_dict_merged)) # List all successfully added columns
      
      if(length(added_cols_check) == 2) { # Check if the essential ones are present
        n_non_na_short_code <- sum(!is.na(nmr_dict_merged$short_code) & nzchar(nmr_dict_merged$short_code))
        n_non_na_label_short <- sum(!is.na(nmr_dict_merged$label_short) & nzchar(nmr_dict_merged$label_short))
        message(glue::glue("    Successfully merged columns: {paste(all_added_cols, collapse=', ')}")) # Report all added columns
        message(glue::glue("      Non-NA & non-empty counts: short_code={n_non_na_short_code}, label_short={n_non_na_label_short} (out of {nrow(nmr_dict_merged)} rows)"))
        
        # Assign the merged result back
        nmr_dict_enhanced <- nmr_dict_merged
        
      } else {
        warning("  Merge function completed, but the required new columns ('short_code', 'label_short') were not present in the final result. Merge failed silently. Keeping base dictionary.")
        # Keep nmr_dict_enhanced as the original nmr_dict_base in this failure case
        nmr_dict_enhanced <- nmr_dict_base
      }
    } else {
      # can_merge is FALSE, warnings already issued
      message("  Merge skipped due to missing keys or target columns.")
      nmr_dict_enhanced <- nmr_dict_base # Ensure it remains the base version
    }
  } else {
    # meta_anno is NULL or empty
    warning("  metabolite_annotation.csv was empty or could not be processed.")
    nmr_dict_enhanced <- nmr_dict_base # Ensure it remains the base version
  }
} else {
  message("  Additional annotation file not found: ", new_dict_path, ". Skipping merge.")
  nmr_dict_enhanced <- nmr_dict_base # Ensure it remains the base version
}
# --- Assign the potentially enhanced dictionary back to the main variable ---
nmr_dict <- nmr_dict_enhanced

# ------------------------------ SAVE ARTIFACTS ----------------------------------
cat("\nSECTION 6: SAVE DICTIONARIES\n"); cat(strrep("-", 79), "\n", sep = "")

# master dict (keep key columns)
master_keep <- c("source_file","var","field_id","field_id_num","instance","array",
                 "category_hint","nice_name","nice_name_cn","source_hint",
                 "nmr_name_en","nmr_name_cn","nmr_cat_detail","nmr_cat_top","unit_final")
master_keep <- intersect(master_keep, names(field_master))

fwrite(field_master[, ..master_keep], file.path(INT_DIR, "field_master_dict.csv"))
fwrite(nmr_dict, file.path(INT_DIR, "nmr_biomarker_dictionary.csv"))

cat("  - Saved field_master_dict.csv & nmr_biomarker_dictionary.csv\n")

# log file
logfile <- file.path(LOG_DIR, "step2_dictionary_report.txt")
con <- file(logfile, open = "wt")
sink(con, type = "output", split = FALSE)

cat("STEP2 DICTIONARY REPORT\n"); cat(strrep("=", 80), "\n")
cat(sprintf("Run Time: %s\n", Sys.time()))
cat(sprintf("Project Root: %s\n\n", ROOT_DIR))
cat("[SUMMARY]\n")
cat(sprintf("Rows total: %d | with field_id: %d | with names: %d | NMR: %d | QC codebook: %s\n\n",
            n_total, n_with_field, n_with_names, n_nmr, ifelse(qc_loaded, "YES","NO")))
cat("[EXAMPLES]\n")
print(head(field_master[!is.na(field_id),
                        .(source_file,var,field_id,instance,array,category_hint,nice_name,nmr_name_en,unit_final)], 15))
cat("\n[NOTE] QC codebook saved separately as qc_codebook.csv; no per-field merge here.\n")
cat(strrep("=", 80), "\n")

sink(type = "output")
close(con)

cat("\n", strrep("=", 80), "\n", sep = "")
cat("STEP 2 COMPLETED SUCCESSFULLY\n")
cat(strrep("=", 80), "\n", sep = "") 

##### <<< END Step2.R <<< #####


##### >>> BEGIN Step3.1删除alcohol.R >>> #####

#!/usr/bin/env Rscript
# =============================================================================
# Step 3 (FINAL, FIXED & LIGHT-ENHANCED)
# - Minimal I/O, memory-safe, header-driven
# - Robust to optional columns missing (no hard stops)
# - Produces analysis-ready core table for downstream models
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
})

# ------------------------------ PATHS & LOGGING --------------------------------
ROOT <- getwd()
RAW  <- file.path(ROOT, "01_raw_data")
INT  <- file.path(ROOT, "03_intermediate_data")
PROC <- file.path(ROOT, "04_processed_data")
LOGD <- file.path(ROOT, "logs")
dir.create(INT,  showWarnings = FALSE, recursive = TRUE)
dir.create(PROC, showWarnings = FALSE, recursive = TRUE)
dir.create(LOGD, showWarnings = FALSE, recursive = TRUE)
cat("STEP 3 (FINAL, FIXED & LIGHT-ENHANCED)\n")
cat(sprintf("Run time: %s\nProject root: %s\n\n", Sys.time(), ROOT))

# ------------------------------ HELPERS ----------------------------------------
safe_num     <- function(x) suppressWarnings(as.numeric(x))
to_lower_chr <- function(x) trimws(tolower(as.character(x)))

winsorize_vec <- function(x, p = c(0.01, 0.99)) {
  x <- as.numeric(x); ok <- is.finite(x)
  if (sum(ok) < 10L) return(x)
  q <- stats::quantile(x[ok], probs = p, na.rm = TRUE)
  x[ok] <- pmin(pmax(x[ok], q[1L]), q[2L]); x
}
z_sc <- function(x) {
  x <- as.numeric(x); m <- mean(x, na.rm = TRUE); s <- stats::sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(NA_real_, length(x)))
  (x - m) / s
}
residual_adjust <- function(y, x, use_log1p = TRUE, min_pairs = 30L) {
  yy <- as.numeric(y); xx <- as.numeric(x)
  ok <- is.finite(yy) & is.finite(xx)
  if (sum(ok) < min_pairs) return(rep(NA_real_, length(yy)))
  if (isTRUE(use_log1p)) {
    yy <- log1p(yy); xx <- log1p(xx)
  }
  fit <- try(stats::lm(yy ~ xx), silent = TRUE)
  if (inherits(fit, "try-error")) return(rep(NA_real_, length(yy)))
  out <- rep(NA_real_, length(yy)); out[ok] <- stats::residuals(fit)
  out
}

# ---- 分隔符侦测，尽量一致于 Step1 ----
guess_sep <- function(filepath, max_bytes = 1048576L) {
  ext <- tolower(tools::file_ext(filepath))
  if (ext %in% c("tsv")) return("\t")
  con <- file(filepath, open = "rb"); on.exit(close(con), add = TRUE)
  raw <- readBin(con, what = "raw", n = max_bytes)
  if (length(raw) == 0L) return(",")
  first_line <- sub("\r?\n.*$", "", rawToChar(raw))
  n_comma <- length(gregexpr(",", first_line, fixed = TRUE)[[1]])
  n_tab   <- length(gregexpr("\t", first_line, fixed = TRUE)[[1]])
  n_semi  <- length(gregexpr(";", first_line, fixed = TRUE)[[1]])
  sep <- c(",", "\t", ";")[which.max(c(n_comma, n_tab, n_semi))]
  if (is.na(sep)) sep <- ","
  sep
}

# ---- numeric-safe row means over existing columns ----
rowmean_num <- function(DT, cols) {
  cols <- intersect(cols, names(DT))
  if (!length(cols)) return(rep(NA_real_, nrow(DT)))
  suppressWarnings({
    tmp <- lapply(DT[, ..cols], function(x) as.numeric(x))
  })
  suppressWarnings(as.numeric(rowMeans(as.data.frame(tmp), na.rm = TRUE)))
}
# ---- defensive helper: only use columns that exist ----
use_cols <- function(DT, cols) intersect(cols, names(DT))

# ------------------------------ TARGET COLUMNS ---------------------------------
# Dietary (Oxford WebQ)  —— 主暴露 + 校正
FIB_PAT <- "^p26017(_i\\d+)?$"   # fibre（Englyst）  (UKB 官方定义)  # see web cite
ENG_PAT <- "^p26002(_i\\d+)?$"   # energy (kJ)       (UKB 官方定义)
# 可选例：Sodium（若有需要时才启用；不纳入必读集合）
SOD_PAT <- "^p26052(_i\\d+)?$"   # sodium (mg)       (UKB 官方定义)

# IPAQ questionnaire（四实例）
PA_TOT_PAT   <- "^p22040(_i\\d+)?$"
WALK_DAY_PAT <- "^p864(_i\\d+)?$"; WALK_MIN_PAT <- "^p874(_i\\d+)?$"
MOD_DAY_PAT  <- "^p884(_i\\d+)?$"; MOD_MIN_PAT  <- "^p894(_i\\d+)?$"
VIG_DAY_PAT  <- "^p904(_i\\d+)?$"; VIG_MIN_PAT  <- "^p914(_i\\d+)?$"

# Sedentary (h/day)
TV_PAT  <- "^p1070(_i\\d+)?$"
PC_PAT  <- "^p1080(_i\\d+)?$"
DRV_PAT <- "^p1090(_i\\d+)?$"

# Covariates
SEX_PAT <- "^p31(_i\\d+)?$"
AGE_PAT <- "^p21003(_i\\d+)?$"
BMI_PAT <- "^p21001(_i\\d+)?$"
ALC_PAT <- "^p1558(_i\\d+)?$"     # alcohol frequency（Touchscreen）
DM_PAT  <- "^p2443(_i\\d+)?$"     # diabetes（若存在）
SMK_COL <- "p20116_i0"            # smoking status（来自 p20116.csv）

# ------------------------------ LOCATE FILES -----------------------------------
pick_existing <- function(cands) {
  for (bn in cands) {
    p <- file.path(RAW, bn)
    if (file.exists(p)) return(p)
  }
  # 递归在子目录找
  hits <- list.files(RAW, pattern = paste0("^(", paste(cands, collapse="|"), ")$"),
                     recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(hits)) hits[1] else NA_character_
}
sheet2_path <- pick_existing(c("Sheet2.csv","sheet2.csv"))
sheet1_path <- pick_existing(c("Sheet1.csv","sheet1.csv"))
smoke_path  <- pick_existing(c("p20116.csv","P20116.csv"))
if (is.na(sheet2_path)) stop("Cannot find Sheet2.csv in 01_raw_data/.")

cat(sprintf("Using Sheet2: %s\n", basename(sheet2_path)))
if (!is.na(sheet1_path)) cat(sprintf("Using Sheet1: %s\n", basename(sheet1_path)))
if (!is.na(smoke_path))  cat(sprintf("Using Smoking: %s\n", basename(smoke_path)))
smk <- NULL   # ← 确保后面使用 if (!is.null(smk)) 时对象已定义
# ------------------------------ READ HEADERS -----------------------------------
sep2 <- guess_sep(sheet2_path)
hdr2 <- suppressWarnings(fread(sheet2_path, nrows = 0, sep = sep2))
nm2  <- names(hdr2)
pick <- function(pat, nms) grep(pat, nms, value = TRUE)

# —— 主来源：Sheet2（必要/可选列识别）
fib_cols      <- pick(FIB_PAT, nm2);    eng_cols      <- pick(ENG_PAT, nm2)
pa_cols       <- pick(PA_TOT_PAT, nm2)
walk_day_cols <- pick(WALK_DAY_PAT, nm2); walk_min_cols <- pick(WALK_MIN_PAT, nm2)
mod_day_cols  <- pick(MOD_DAY_PAT, nm2); mod_min_cols  <- pick(MOD_MIN_PAT, nm2)
vig_day_cols  <- pick(VIG_DAY_PAT, nm2); vig_min_cols  <- pick(VIG_MIN_PAT, nm2)
tv_cols       <- pick(TV_PAT, nm2);     pc_cols <- pick(PC_PAT, nm2); drv_cols <- pick(DRV_PAT, nm2)
sex_cols      <- pick(SEX_PAT, nm2);    age_cols2 <- pick(AGE_PAT, nm2); bmi_cols2 <- pick(BMI_PAT, nm2)
alc_cols      <- pick(ALC_PAT, nm2);    dm_cols   <- pick(DM_PAT, nm2)

# ---- 仅把“必须列”放入 need2（Sodium p26052 为可选，不强制） ----
need2 <- unique(c(
  "eid",
  fib_cols, eng_cols,
  pa_cols,
  walk_day_cols, walk_min_cols,
  mod_day_cols,  mod_min_cols,
  vig_day_cols,  vig_min_cols,
  tv_cols, pc_cols, drv_cols,
  sex_cols, age_cols2, bmi_cols2, alc_cols, dm_cols
))
need2 <- intersect(need2, nm2)

# 读 Sheet2（只读需要列）
dt2 <- suppressWarnings(fread(sheet2_path, sep = sep2, select = need2, showProgress = FALSE))
stopifnot("eid" %in% names(dt2)); dt2[, eid := as.character(eid)]
n <- nrow(dt2); cat(sprintf("Sheet2 rows: %d\n", n))

# # ---- Sheet1（可选，Age/BMI/久坐/协变量回退来源，一次性选全需要的列） ----
dt1 <- NULL
if (!is.na(sheet1_path) && file.exists(sheet1_path)) {
  sep1 <- guess_sep(sheet1_path)
  # 先读表头，枚举可用列名
  hdr1 <- suppressWarnings(fread(sheet1_path, nrows = 0, sep = sep1))
  nm1  <- names(hdr1)
  # 以表头为基准匹配所有可能回退的列（注意：此时还没读数据体）
  pick  <- function(pat, nms) grep(pat, nms, value = TRUE)
  tv1   <- pick(TV_PAT,  nm1)
  pc1   <- pick(PC_PAT,  nm1)
  drv1  <- pick(DRV_PAT, nm1)
  sex1  <- pick(SEX_PAT, nm1)      # p31
  age1  <- pick(AGE_PAT, nm1)      # p21003_i*
  bmi1  <- pick(BMI_PAT, nm1)      # p21001_i*
  alc1  <- pick(ALC_PAT, nm1)      # p1558_i*
  dm1   <- pick(DM_PAT,  nm1)      # p2443_i*（若存在）
  
  # —— 一次性列选择（含 p1558_i0）——
  alc_col1 <- if ("p1558_i0" %in% nm1) "p1558_i0" else character(0)
  
  need1 <- unique(c(
    "eid",
    grep(AGE_PAT, nm1,  value = TRUE),
    grep(BMI_PAT, nm1,  value = TRUE),
    grep(SEX_PAT, nm1,  value = TRUE),
    grep(TV_PAT,  nm1,  value = TRUE),
    grep(PC_PAT,  nm1,  value = TRUE),
    grep(DM_PAT,  nm1,  value = TRUE), 
    grep(DRV_PAT, nm1,  value = TRUE),
    alc_col1                         # <- 关键：显式加入 p1558_i0
  ))
  need1 <- intersect(need1, nm1)
  dt1 <- suppressWarnings(fread(sheet1_path, sep = sep1, select = need1, showProgress = FALSE))
  dt1[, eid := as.character(eid)]
}

# ------------------------------ FIBRE & ENERGY ---------------------------------
if (!length(fib_cols)) stop("No p26017 (fibre) columns in Sheet2.")
if (!length(eng_cols)) stop("No p26002 (energy) columns in Sheet2.")

# 统一数值化
numify <- function(cols) if (length(cols)) dt2[, (cols) := lapply(.SD, safe_num), .SDcols = cols]
numify(c(fib_cols, eng_cols))

kJ_to_kcal <- function(x) x/4.184
inst_ids <- 0:4

# 逐实例抽列（若某实例缺列，则给 NA 占位）
get_i <- function(base, i) paste0(base, "_i", i)
fib_mat <- lapply(inst_ids, function(i){ c <- get_i("p26017", i); if (c %in% names(dt2)) dt2[[c]] else rep(NA_real_, n) })
eng_mat <- lapply(inst_ids, function(i){ c <- get_i("p26002", i); if (c %in% names(dt2)) dt2[[c]] else rep(NA_real_, n) })

# 转成 data.frame，便于按列处理
fib_mat <- as.data.frame(fib_mat); names(fib_mat) <- paste0("f_i", inst_ids)
eng_mat <- as.data.frame(eng_mat); names(eng_mat) <- paste0("e_i", inst_ids)

# 每个实例的 kcal、有效性（500–6000）掩码
eng_kcal_mat <- as.data.frame(lapply(eng_mat, kJ_to_kcal))
valid_mat <- as.data.frame(lapply(eng_kcal_mat, function(e) is.finite(e) & e >= 500 & e <= 6000))

# 实例内“残差法”（log1p）；对每一列在“有效能量”样本上拟合并回填到对应行
resid_mat <- as.data.frame(mapply(function(f, e, v){
  out <- rep(NA_real_, n)
  ok  <- is.finite(f) & is.finite(e) & v
  if (sum(ok) >= 30L) {  # 与 residual_adjust 的最小样本相匹配
    out[ok] <- residual_adjust(f[ok], e[ok], use_log1p = TRUE, min_pairs = 30L)
  }
  out
}, fib_mat, eng_mat, valid_mat, SIMPLIFY = FALSE))

# 实例内“密度法”（g/1000 kcal）
dens_mat <- as.data.frame(mapply(function(f, ek, v){
  out <- rep(NA_real_, n)
  ok  <- is.finite(f) & is.finite(ek) & v
  out[ok] <- f[ok] / (ek[ok]/1000)
  out
}, fib_mat, eng_kcal_mat, valid_mat, SIMPLIFY = FALSE))

# 人内汇总（对每人跨实例求均值），再做轻度稳健处理
fibre_resid_mean <- suppressWarnings(as.numeric(rowMeans(resid_mat, na.rm = TRUE)))
fibre_resid_z    <- z_sc(winsorize_vec(fibre_resid_mean))  # 先 winsorize 再 Z，更稳

fibre_per_1000   <- suppressWarnings(as.numeric(rowMeans(dens_mat,  na.rm = TRUE)))
fibre_per_1000   <- winsorize_vec(fibre_per_1000)

# 同时保留“原始均值”（未能量校正），以便描述性统计/敏感性
fibre_g      <- suppressWarnings(as.numeric(rowMeans(fib_mat, na.rm = TRUE)))
energy_kJ    <- suppressWarnings(as.numeric(rowMeans(eng_mat, na.rm = TRUE)))
energy_kcal  <- suppressWarnings(as.numeric(rowMeans(eng_kcal_mat, na.rm = TRUE)))

# 记录有效 WebQ 天数（能量在 500–6000 的实例数）
n_webq_valid <- rowSums(as.data.frame(valid_mat), na.rm = TRUE)
# ------------------------------ IPAQ TOTAL -------------------------------------
derive_MET <- function(day, min, MET) {
  d <- as.numeric(day); m <- as.numeric(min)
  ifelse(is.finite(d) & is.finite(m), d * m * MET, NA_real_)
}

# 若 p22040 存在，直接均值；否则用 walk/mod/vig 组合构造
numify(c(pa_cols, walk_day_cols, walk_min_cols, mod_day_cols, mod_min_cols, vig_day_cols, vig_min_cols))
pa_total_mean <- if (length(pa_cols)) {
  rowmean_num(dt2, pa_cols)
} else {
  walk_MET <- if (length(walk_day_cols) && length(walk_min_cols)) derive_MET(rowmean_num(dt2, walk_day_cols), rowmean_num(dt2, walk_min_cols), 3.3) else NA_real_
  mod_MET  <- if (length(mod_day_cols)  && length(mod_min_cols))  derive_MET(rowmean_num(dt2, mod_day_cols),  rowmean_num(dt2, mod_min_cols),  4.0) else NA_real_
  vig_MET  <- if (length(vig_day_cols)  && length(vig_min_cols))  derive_MET(rowmean_num(dt2, vig_day_cols),  rowmean_num(dt2, vig_min_cols),  8.0) else NA_real_
  suppressWarnings(as.numeric(walk_MET)) + suppressWarnings(as.numeric(mod_MET)) + suppressWarnings(as.numeric(vig_MET))
}

# ------------------------------ SEDENTARY (H/D) --------------------------------
nm1 <- if (!is.null(dt1)) names(dt1) else character(0)
tv2  <- use_cols(dt2, tv_cols);  pc2  <- use_cols(dt2, pc_cols);  drv2 <- use_cols(dt2, drv_cols)
tv1  <- if (length(nm1)) intersect(pick(TV_PAT,  nm1), nm1) else character(0)
pc1  <- if (length(nm1)) intersect(pick(PC_PAT,  nm1), nm1) else character(0)
drv1 <- if (length(nm1)) intersect(pick(DRV_PAT, nm1), nm1) else character(0)
numify(c(tv2, pc2, drv2))
tv_mean  <- if (length(tv2))  rowmean_num(dt2, tv2) else if (length(tv1))  rowmean_num(dt1, tv1) else rep(NA_real_, n)
pc_mean  <- if (length(pc2))  rowmean_num(dt2, pc2) else if (length(pc1))  rowmean_num(dt1, pc1) else rep(NA_real_, n)
drv_mean <- if (length(drv2)) rowmean_num(dt2, drv2) else if (length(drv1)) rowmean_num(dt1, drv1) else rep(NA_real_, n)

# ------------------------------ COVARIATES -------------------------------------
# 先在 Sheet2 中找；若全缺失，再从 Sheet1 回退
nm1 <- if (!is.null(dt1)) names(dt1) else character(0)

sex_cols1 <- if (length(nm1)) grep(SEX_PAT, nm1,  value = TRUE) else character(0)
age_cols1 <- if (length(nm1)) grep(AGE_PAT, nm1,  value = TRUE) else character(0)
bmi_cols1 <- if (length(nm1)) grep(BMI_PAT, nm1,  value = TRUE) else character(0)
alc_cols1 <- if (length(nm1)) grep(ALC_PAT, nm1,  value = TRUE) else character(0)
dm_cols1  <- if (length(nm1)) grep(DM_PAT,  nm1,  value = TRUE) else character(0)
# ---- 协变量数值化/重编码（覆盖 dt2 与 dt1）
# 先对 Sheet2 的数值列数值化（已有）
numify(c(age_cols2, bmi_cols2))

# 再对 Sheet1 的候选列数值化（这里直接对 dt1 里所有可能列做一遍，安全且简单）
if (!is.null(dt1)) {
  nm1 <- names(dt1)
  # 找出 dt1 里与协变量相关的列
  age_cols1 <- grep(AGE_PAT, nm1, value = TRUE)
  bmi_cols1 <- grep(BMI_PAT, nm1, value = TRUE)
  # Alcohol（p1558_i*）和 Diabetes（p2443_i*）是文本，不要数值化
  if (length(age_cols1)) dt1[, (age_cols1) := lapply(.SD, safe_num), .SDcols = age_cols1]
  if (length(bmi_cols1)) dt1[, (bmi_cols1) := lapply(.SD, safe_num), .SDcols = bmi_cols1]
}

# Alcohol intake frequency (UKB p1558) —— 英文 → 等级(1..6)
# 1=Never, 2=Special occasions only, 3=1–3/month,
# 4=1–2/week, 5=3–4/week, 6=Daily or almost daily

# ---- 协变量数值化/重编码（覆盖 dt2 与 dt1） ----
# ...（你已有：numify、dt1 数值化等）

# === 新增：缺失的重编码函数（先定义，后调用） ===
# UKB p31：0=Female, 1=Male；也兼容 "female/male/f/m/0/1/2"
recode_sex <- function(x){
  z0 <- trimws(as.character(x))
  # UKB 常见缺失码统一置 NA
  z0[z0 %in% c("-1","-3","-7","-818")] <- NA
  z <- tolower(z0)
  out <- rep(NA_integer_, length(z))
  out[z %in% c("1","male","m")]    <- 1L  # Male
  out[z %in% c("0","female","f")]  <- 0L  # Female
  out
}
# Yes/No 二元：兼容 yes/no/y/n/1/0/2
recode_yesno <- function(x){
  z0 <- trimws(as.character(x))
  # UKB 缺失/拒答统一 NA
  z0[z0 %in% c("-1","-3","-7","-818")] <- NA
  z <- tolower(z0)
  out <- rep(NA_integer_, length(z))
  out[z %in% c("1","yes","y")] <- 1L
  out[z %in% c("0","no","n")]  <- 0L
  out
}

# === 你已有的 alcohol 重编码留在这下面（保持不变/或用最新版） ===
# Alcohol intake frequency (UKB p1558) —— 英文 → 等级(1..6)
# 1=Never, 2=Special occasions only, 3=1–3/month,
# 4=1–2/week, 5=3–4/week, 6=Daily or almost daily
recode_alcohol <- function(x){
  if (is.numeric(x)) return(as.integer(x))
  z  <- tolower(trimws(as.character(x)))
  zz <- gsub("[^a-z]+", " ", z)  # 归一化空白/符号，提升鲁棒性
  
  out <- rep(NA_integer_, length(zz))
  out[grepl("\\bdaily\\b|almost daily", zz)]                    <- 6L
  out[grepl("three\\s*(or|/)\\s*four\\s*times?\\s*a\\s*week", zz)] <- 5L
  out[grepl("once\\s*(or|/)\\s*twice\\s*times?\\s*a\\s*week", zz) |
        grepl("once\\s*(or|/)\\s*twice\\s*a\\s*week", zz)]         <- 4L
  out[grepl("one\\s*(or|/)\\s*three\\s*times?\\s*a\\s*month", zz) |
        grepl("one\\s*to\\s*three\\s*times?\\s*a\\s*month", zz)]   <- 3L
  out[grepl("special\\s+occasion(s)?\\s+only", zz)]              <- 2L  # 关键：支持 occasions 复数
  out[grepl("\\bnever\\b", zz)]                                  <- 1L
  # 明确缺失
  out[grepl("prefer\\s*not\\s*to\\s*answer|do\\s*not\\s*know", zz)] <- NA_integer_
  out
}

# === 新增：Smoking (p20116) 重编码 ===
# 0=Never, 1=Previous, 2=Current
recode_smoking <- function(x){
  z0 <- trimws(as.character(x))
  # UKB 常见缺失码统一置 NA
  z0[z0 %in% c("-1","-3","-7","-818", "prefer not to answer", "do not know")] <- NA
  z <- tolower(z0)
  out <- rep(NA_character_, length(z))
  out[z %in% c("2","current")]  <- "Current"
  out[z %in% c("1","previous")] <- "Previous"
  out[z %in% c("0","never")]    <- "Never"
  # 确保因子水平顺序
  factor(out, levels = c("Never", "Previous", "Current"))
}

# ---- 行均值：先用 Sheet2；若全 NA 再回退 Sheet1
age <- {
  v <- rowmean_num(dt2, age_cols2)
  if (sum(is.finite(v)) == 0L && !is.null(dt1)) {
    age_cols1 <- grep(AGE_PAT, names(dt1), value = TRUE)
    if (length(age_cols1)) v <- rowmean_num(dt1, age_cols1)
  }
  v
}

bmi <- {
  v <- rowmean_num(dt2, bmi_cols2)
  if (sum(is.finite(v)) == 0L && !is.null(dt1)) {
    bmi_cols1 <- grep(BMI_PAT, names(dt1), value = TRUE)
    if (length(bmi_cols1)) v <- rowmean_num(dt1, bmi_cols1)
  }
  v
}

# 类别/编码变量：优先 Sheet2，缺则 Sheet1；随后重编码
sex_raw <- if (length(sex_cols)) dt2[[sex_cols[1L]]] else if (!is.null(dt1)) {
  sx1 <- grep(SEX_PAT, names(dt1), value = TRUE); if (length(sx1)) dt1[[sx1[1L]]] else NA
} else NA

# ---- Alcohol：优先用 Sheet1 的 p1558_i0；若无，再回退 ----
alc_raw <- if (!is.null(dt1) && "p1558_i0" %in% names(dt1)) {
  dt1[["p1558_i0"]]
} else if (length(alc_cols)) {
  dt2[[alc_cols[1L]]]                 # 万一 Sheet2 也有
} else if (!is.null(dt1)) {
  # 最末回退：Sheet1 中用正则再找一次 p1558*
  ac1 <- grep(ALC_PAT, names(dt1), value = TRUE)
  if (length(ac1)) dt1[[ac1[1L]]] else NA
} else {
  NA
}


dm_raw  <- if (length(dm_cols))  dt2[[dm_cols[1L]]]  else if (!is.null(dt1)) {
  d1 <- grep(DM_PAT, names(dt1), value = TRUE); if (length(d1)) dt1[[d1[1L]]] else NA
} else NA

sex      <- recode_sex(sex_raw)
alcohol  <- recode_alcohol(alc_raw)   # UKB p1558 典型为 1..6；函数已兼容字符串
diabetes <- recode_yesno(dm_raw)      # 若为 0/1/Yes/No/Do not know/Prefer... 均做宽松转码

# ------------------------------ SMOKING MERGE (p20116_i0) -----------------------
# 说明：文件已在上文定位为 smoke_path，字段名在 SMK_COL 中（默认 "p20116_i0"）
if (!is.na(smoke_path) && file.exists(smoke_path)) {
  sepS <- guess_sep(smoke_path)
  hdrS <- suppressWarnings(fread(smoke_path, nrows = 0, sep = sepS))
  nmsS <- names(hdrS)
  if (all(c("eid", SMK_COL) %in% nmsS)) {
    smk <- suppressWarnings(
      fread(smoke_path, sep = sepS, select = c("eid", SMK_COL), showProgress = FALSE)
    )
    smk[, eid := as.character(eid)]
    # Recode smoking immediately and drop the raw column to keep the table lean
    setnames(smk, SMK_COL, "smoking_raw")
    smk[, smoking := recode_smoking(smoking_raw)]
    smk[, smoking_raw := NULL]
    smk <- unique(smk, by = "eid")
  } else {
    warning(sprintf("Smoking file present but missing required columns: need eid + %s; skipping smoking merge.", SMK_COL))
  }
}

# ------------------------------ ASSEMBLE CORE -----------------------------------
# 若历史命名存在 fibre_mean/energy_kJ，则在此就地统一为 fibre_g / energy_kcal
if (exists("fibre_mean") && !exists("fibre_g")) fibre_g <- fibre_mean
if (exists("energy_kJ")  && !exists("energy_kcal")) energy_kcal <- energy_kJ / 4.184
if (exists("fibre_per_1000") && !exists("fibre_per_1000kcal")) fibre_per_1000kcal <- fibre_per_1000

core <- data.table(
  eid                = dt2$eid,
  
  # —— 饮食（主暴露与派生）——
  fibre_g            = fibre_g,                       # 原始人均纤维（g/day）
  energy_kcal        = energy_kcal,                   # 能量（kcal；Step5 以此为协变量）
  fibre_per_1000kcal = if (exists("fibre_per_1000kcal")) fibre_per_1000kcal else fibre_per_1000,
  fibre_resid_z      = fibre_resid_z,                 # 残差法 + winsorize + z
  n_webq_valid       = n_webq_valid,                  # WebQ 有效天数（能量 500–6000）
  
  # —— PA / SB ——（优先 Sheet2，必要时已在上游回退 Sheet1）
  pa_total_METmin    = pa_total_mean,                 # 直用 p22040 或 walk/mod/vig 组合
  tv_h               = tv_mean,
  pc_h               = pc_mean,
  drive_h            = drv_mean,
  
  # —— 协变量 ——（优先 Sheet2，必要时回退 Sheet1）
  age                = age,
  bmi                = bmi,
  sex                = sex,
  alcohol_freq       = alcohol,
  diabetes           = diabetes
)

# 将吸烟合并至 core（若上游成功读到 p20116）
if (!is.null(smk)) core <- smk[core, on = "eid"]


# ------------------------------ SAVE -------------------------------------------
outf <- file.path(PROC, "step3_core.tsv")
fwrite(core, outf, sep = "\t")
cat(sprintf("\nSaved analysis-ready core: %s (n=%d, p=%d)\n", outf, nrow(core), ncol(core)))

# ------------------------------ SUMMARY PRINT ----------------------------------
report_file <- file.path(LOGD, "step3_report.txt")

# ---- 先定义 col_lines（初始化）----
col_lines <- data.table(
  category = c("Fibre (p26017)", "Energy (p26002)", "IPAQ total (p22040)",
               "Walk Day/Min", "Moderate Day/Min", "Vigorous Day/Min",
               "Sedentary TV/PC/Drive", "Covariates Age/BMI/Sex/Alcohol/DM"),
  n_cols = c(length(fib_cols), length(eng_cols), length(pa_cols),
             length(walk_day_cols) + length(walk_min_cols),
             length(mod_day_cols)  + length(mod_min_cols),
             length(vig_day_cols)  + length(vig_min_cols),
             length(tv_cols) + length(pc_cols) + length(drv_cols),
             length(age_cols2) + length(bmi_cols2) + length(sex_cols) + length(alc_cols) + length(dm_cols))
)
fallback_counts <- data.table(
    category = c("Sedentary (Sheet1 fallback)",
                                 "Covariates (Sheet1 fallback)"),
    n_cols = c(if (!is.null(dt1)) length(grep(TV_PAT, names(dt1), value=TRUE)) +
                                 length(grep(PC_PAT, names(dt1), value=TRUE)) +
                                 length(grep(DRV_PAT, names(dt1), value=TRUE)) else 0L,
                             if (!is.null(dt1)) length(grep(AGE_PAT, names(dt1), value=TRUE)) +
                                 length(grep(BMI_PAT, names(dt1), value=TRUE)) +
                                 length(grep(SEX_PAT, names(dt1), value=TRUE)) +
                                 length(grep(ALC_PAT, names(dt1), value=TRUE)) +
                                 length(grep(DM_PAT,  names(dt1), value=TRUE)) else 0L)
  )
col_lines <- rbind(col_lines, fallback_counts, fill = TRUE)

nn_summary <- data.table(
  var  = c("fibre_g","energy_kcal","fibre_resid_z","fibre_per_1000kcal",
           "pa_total_METmin","tv_h","pc_h","drive_h","age","bmi","sex","alcohol_freq","diabetes","n_webq_valid"),
  nn   = c(sum(is.finite(core$fibre_g)), sum(is.finite(core$energy_kcal)),
           sum(is.finite(core$fibre_resid_z)), sum(is.finite(core$fibre_per_1000kcal)),
           sum(is.finite(core$pa_total_METmin)), sum(is.finite(core$tv_h)), sum(is.finite(core$pc_h)), sum(is.finite(core$drive_h)),
           sum(is.finite(core$age)), sum(is.finite(core$bmi)), sum(!is.na(core$sex)), sum(!is.na(core$alcohol_freq)), sum(!is.na(core$diabetes)),
           sum(is.finite(core$n_webq_valid)))
)
nn_summary[, pct := round(100 * nn / nrow(core), 2)]


# 仅用 capture.output 抓取报告文本（包含 warning/message）
report_text <- capture.output(
  withCallingHandlers({
    
    cat("\n", strrep("=", 80), "\n", sep = "")
    cat("STEP 3 REPORT (data, variables, counts, distributions)\n")
    cat(strrep("-", 80), "\n", sep = "")
    
    # 0) 基本信息
    cat(sprintf("Run time         : %s\n", Sys.time()))
    cat(sprintf("Project root     : %s\n", ROOT))
    cat(sprintf("Raw files        : Sheet2=%s | Sheet1=%s | Smoking=%s\n",
                basename(sheet2_path),
                ifelse(is.na(sheet1_path), "NA", basename(sheet1_path)),
                ifelse(is.na(smoke_path),  "NA", basename(smoke_path))))
    cat("\n")
    
    # 小工具
    head_str <- function(x, k=10) paste(head(x, k), collapse=", ")
    nn  <- function(x) sum(is.finite(as.numeric(x)), na.rm = TRUE)
    pct <- function(x) round(100 * mean(!is.na(x)), 2)
    qq  <- function(x){ q <- stats::quantile(as.numeric(x), probs=c(.01,.99), na.rm=TRUE);
    sprintf("(%.3f, %.3f)", q[1], q[2]) }
    tb  <- function(x, k=10){ y <- sort(table(x, useNA="ifany"), decreasing=TRUE); head(y, k) }
    
    # 1) 列清单
    cat("[Matched columns]\n")
    cat(sprintf("  Fibre (p26017): %d -> %s\n", length(fib_cols), head_str(fib_cols)))
    cat(sprintf("  Energy(p26002): %d -> %s\n", length(eng_cols), head_str(eng_cols)))
    cat(sprintf("  IPAQ  (p22040): %d -> %s\n", length(pa_cols),  head_str(pa_cols)))
    cat(sprintf("  WalkDay/Min   : %d/%d (Sheet2)\n", length(walk_day_cols), length(walk_min_cols)))
    cat(sprintf("  ModDay/Min    : %d/%d (Sheet2)\n", length(mod_day_cols),  length(mod_min_cols)))
    cat(sprintf("  VigDay/Min    : %d/%d (Sheet2)\n", length(vig_day_cols),  length(vig_min_cols)))
    cat(sprintf("  Sedentary TV/PC/Drive (Sheet2): %d/%d/%d\n",
                length(tv_cols), length(pc_cols), length(drv_cols)))
    cat(sprintf("  Covariates Age/BMI/Sex/Alcohol/Diabetes: %d/%d/%d/%d/%d (Sheet2 hits)\n",
                length(age_cols2), length(bmi_cols2), length(sex_cols), length(alc_cols), length(dm_cols)))
    
    if (!is.null(dt1)) {
      nm1 <- names(dt1)
      wday1 <- grep(WALK_DAY_PAT, nm1, value=TRUE);  wmin1 <- grep(WALK_MIN_PAT, nm1, value=TRUE)
      mday1 <- grep(MOD_DAY_PAT,  nm1, value=TRUE);  mmin1 <- grep(MOD_MIN_PAT,  nm1, value=TRUE)
      vday1 <- grep(VIG_DAY_PAT,  nm1, value=TRUE);  vmin1 <- grep(VIG_MIN_PAT,  nm1, value=TRUE)
      tv1   <- grep(TV_PAT,  nm1, value=TRUE)
      pc1   <- grep(PC_PAT,  nm1, value=TRUE)
      drv1  <- grep(DRV_PAT, nm1, value=TRUE)
      age1  <- grep(AGE_PAT, nm1, value=TRUE)
      bmi1  <- grep(BMI_PAT, nm1, value=TRUE)
      sex1  <- grep(SEX_PAT, nm1, value=TRUE)
      alc1  <- grep(ALC_PAT, nm1, value=TRUE)
      dm1   <- grep(DM_PAT,  nm1, value=TRUE)
      cat(sprintf("  Walk/Mod/Vig Day/Min (Sheet1 fallback): %d/%d | %d/%d | %d/%d\n",
                  length(wday1), length(wmin1), length(mday1), length(mmin1), length(vday1), length(vmin1)))
      cat(sprintf("  Sedentary TV/PC/Drive (Sheet1 fallback): %d/%d/%d\n",
                  length(tv1), length(pc1), length(drv1)))
      cat(sprintf("  Covariates fallback on Sheet1: Age=%d BMI=%d Sex=%d Alcohol[p1558_i*]=%d Diabetes=%d\n",
                  length(age1), length(bmi1), length(sex1), length(alc1), length(dm1)))
    }
    cat("\n")
    
    # 2) 非缺失
    cat("[Non-missing counts]\n")
    cat(sprintf("  fibre_g=%d | energy_kcal=%d | fibre_resid_z=%d | fibre_per_1000kcal=%d\n",
                nn(core$fibre_g), nn(core$energy_kcal), nn(core$fibre_resid_z), nn(core$fibre_per_1000kcal)))
    cat(sprintf("  pa_total_METmin=%d | tv=%d | pc=%d | drive=%d\n",
                nn(core$pa_total_METmin), nn(core$tv_h), nn(core$pc_h), nn(core$drive_h)))
    cat(sprintf("  age=%d | bmi=%d | sex(present%%)=%.2f | alcohol_freq(present%%)=%.2f | diabetes(present%%)=%.2f\n",
                nn(core$age), nn(core$bmi), pct(core$sex), pct(core$alcohol_freq), pct(core$diabetes)))
    
    cat("\n")
    
    # 3) 能量有效性/Winsorize
    cat("[Energy validity filter]\n")
    valid_n <- sum(is.finite(energy_kcal) & energy_kcal >= 500 & energy_kcal <= 6000, na.rm=TRUE)
    cat(sprintf("  energy_kcal valid (500–6000): %d / %d (%.2f%%)\n", valid_n, nrow(core), 100*valid_n/nrow(core)))
    cat("[Winsorize quantiles (1%%, 99%%)]\n")
    cat(sprintf("  fibre_g: %s | energy_kcal: %s | fibre_per_1000kcal: %s\n",
                qq(core$fibre_g), qq(core$energy_kcal), qq(core$fibre_per_1000kcal)))
    
    cat("\n")
    cat("[n_webq_valid distribution]\n"); print(table(core$n_webq_valid, useNA="ifany"))
    # 4) 分布
    cat("[Distributions]\n")
    cat("  sex           :\n"); print(tb(core$sex))
    if ("smoking" %in% names(core)) { cat("  smoking       :\n"); print(tb(core$smoking)) }
    cat("  alcohol_freq(1..6) :\n"); print(tb(core$alcohol_freq))
    cat("  diabetes      :\n"); print(tb(core$diabetes))
    cat("\n")
    
    # 5) 产物清单
    cat("[Artifacts]\n")
    cols_csv <- file.path(INT, "step3_columns_used.csv")
    nn_csv   <- file.path(INT, "step3_nonmissing_summary.csv")
    fwrite(col_lines, cols_csv)
    fwrite(nn_summary, nn_csv)
    cat(sprintf("  - Columns used: %s\n", cols_csv))
    cat(sprintf("  - Non-missing summary: %s\n", nn_csv))
    cat(strrep("-", 80), "\n", sep = "")
  },
  warning = function(w){ cat("! WARNING: ", conditionMessage(w), "\n", sep="");
    invokeRestart("muffleWarning") },
  message = function(m){ cat("! MESSAGE: ", conditionMessage(m), "\n", sep="") }
  ))

# 覆盖写入
writeLines(report_text, report_file)
cat(sprintf("Report written: %s (lines: %d)\n", report_file, length(report_text)))
# === REPORT END === 

##### <<< END Step3.1删除alcohol.R <<< #####


##### >>> BEGIN Step4.2.R >>> #####

# =========================================================
# Step4: (A) Diet PCA & (B) NMR QC
# =========================================================
#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

# ---------- PATH ----------
ROOT <- getwd()
RAW  <- file.path(ROOT, "01_raw_data")
INT  <- file.path(ROOT, "03_intermediate_data")
PROC <- file.path(ROOT, "04_processed_data")
LOGD <- file.path(ROOT, "logs")
dir.create(file.path(INT, "diagnostics"), showWarnings = FALSE, recursive = TRUE)

# --- separator guesser (与 Step1/3 保持一致口径) ---
guess_sep <- function(filepath, max_bytes=1048576L){
  ext <- tolower(tools::file_ext(filepath))
  if (ext %in% c("tsv")) return("\t")
  con <- file(filepath, open = "rb"); on.exit(close(con), add = TRUE)
  raw <- readBin(con, what = "raw", n = max_bytes)
  if (!length(raw)) return(",")
  first <- sub("\r?\n.*$", "", rawToChar(raw))
  c(",", "\t", ";")[which.max(c(
    length(gregexpr(",", first, fixed=TRUE)[[1]]),
    length(gregexpr("\t", first, fixed=TRUE)[[1]]),
    length(gregexpr(";", first, fixed=TRUE)[[1]])
  ))]
}
# ---------- INPUTS ----------
sheet2 <- file.path(RAW, "Sheet2.csv")
coref  <- file.path(PROC, "step3_core.tsv")
dictf  <- file.path(INT, "diet_foodgroup_dictionary.csv")
instf  <- file.path(INT, "diet_foodgroup_instances.csv")
stopifnot(file.exists(sheet2), file.exists(coref), file.exists(dictf), file.exists(instf))

# 读核心表（包含 n_webq_valid / energy_kcal 指标）
core <- fread(coref, sep="\t", showProgress=FALSE)[, eid := as.character(eid)]

# 食物组 base 与实例列（来自 Step2）—— 兼容多种列名（field_id_num / foodgroup_base / field_id）
fg_dict <- fread(dictf, showProgress = FALSE)
fg_inst <- fread(instf, showProgress = FALSE)
setnames(fg_inst, tolower(names(fg_inst)))
# 食物组 base 与实例列（来自 Step2）—— 兼容多种列名（field_id_num / foodgroup_base / field_id）

# 解析 base：优先 foodgroup_base，其次 field_id_num，再次 field_id；若都没有，则从 instances 解析
if ("foodgroup_base" %in% names(fg_inst)) {
  fg_inst[, base := sub("^p","", as.character(foodgroup_base))]
} else if ("field_id_num" %in% names(fg_inst)) {
  fg_inst[, base := as.character(field_id_num)]
} else if ("field_id" %in% names(fg_inst)) {
  fg_inst[, base := sub("^p","", as.character(field_id))]
} else {
  # 从 instances 第一个 token 反推 base（形如 p26071_i0）
  fg_inst[, base := vapply(instances, function(s){
    toks <- unlist(strsplit(as.character(s), ";", fixed=TRUE))
    toks <- toks[grepl("^p26(0|1)\\d{2}_i[0-4]$", toks)]
    if (!length(toks)) return(NA_character_)
    sub("^p","", sub("_i[0-4]$", "", toks[1]))
  }, FUN.VALUE = character(1))]
}

# 解析实例列清单：默认列名为 instances；兼容 cols/columns
inst_col <- intersect(c("instances","cols","columns"), names(fg_inst))
if (!length(inst_col)) stop("diet_foodgroup_instances.csv 缺少 'instances' 列。")
fg_inst[, vars := strsplit(fg_inst[[inst_col[1]]], ";", fixed = TRUE)]

# ---- 读入能量列 ----
sep2   <- guess_sep(sheet2)
hdr2   <- names(fread(sheet2, nrows=0, sep=sep2))
eng_cols <- intersect(paste0("p26002_i",0:4), hdr2)
stopifnot(length(eng_cols) >= 1)

cc_eng <- setNames(rep("numeric", length(eng_cols)+1L), c("eid", eng_cols))
cc_eng["eid"] <- "character"
eng_dt <- fread(sheet2, select=c("eid", eng_cols), sep=sep2,
                colClasses=cc_eng, showProgress=TRUE)
setDT(eng_dt); setkey(eng_dt, eid)

# 预先构造 kcal 与 valid 掩码（列表，后续循环直接用）
eng_kcal <- lapply(eng_cols, function(v) eng_dt[[v]]/4.184)
valid_e  <- lapply(eng_kcal, function(e) is.finite(e) & e>=500 & e<=6000)
names(eng_kcal) <- sprintf("e_i%s", sub("^.*_i","", eng_cols))
names(valid_e)  <- names(eng_kcal)

residual_adjust <- function(y,x,min_pairs=30L){
  yy <- as.numeric(y); xx <- as.numeric(x)
  ok <- is.finite(yy) & is.finite(xx)
  if (sum(ok) < min_pairs) return(rep(NA_real_, length(yy)))
  yy <- log1p(yy); xx <- log1p(xx)
  fit <- lm(yy ~ xx)
  out <- rep(NA_real_, length(yy)); out[ok] <- residuals(fit); out
}

# 针对每个 food-group base，逐实例做残差/密度，再人均
scores_resid <- list(); scores_dens <- list(); scores_raw <- list()

# 初始化R自带的文本进度条
pb <- txtProgressBar(min = 0, max = nrow(fg_inst), style = 3)

##preload all food-group columns once >>>
# 1) 汇总所有需要的列名（来自 fg_inst$vars）
all_fg_cols <- unique(unlist(fg_inst$vars, use.names = FALSE))
all_fg_cols <- intersect(all_fg_cols, hdr2)  # 与 Sheet2 实际列名求交集，保证安全

# 2) 一次性读取：eid + 全部食物组列
fg_cols_read <- unique(c("eid", all_fg_cols))
cc_fg <- setNames(rep("numeric", length(fg_cols_read)), fg_cols_read); cc_fg["eid"] <- "character"
food_all <- fread(
  sheet2,
  select       = fg_cols_read,
  sep          = sep2,
  colClasses   = cc_fg,
  showProgress = TRUE
)
setDT(food_all); setkey(food_all, eid)

# 3) 与能量表对齐（以 eng_dt 为主，不丢行）
food_all <- food_all[eng_dt, on = "eid", nomatch = NA]

for (i in seq_len(nrow(fg_inst))) {
  base <- fg_inst$base[i]
  vs   <- fg_inst$vars[[i]]
  food_cols <- c("eid", vs)            
  food_dt   <- food_all[, ..food_cols]
  setDT(food_dt); setkey(food_dt, eid)
  
  # 构造实例矩阵（与 eng_dt 同行数）
  f_list <- lapply(0:4, function(ii){
    v <- sprintf("p%s_i%s", base, ii)
    if (v %in% names(food_dt)) food_dt[[v]] else rep(NA_real_, nrow(food_dt))
  })
  
  # 直接复用预先算好的 eng_kcal/valid_e（按列名取）
  ## （替换开始）—— 用固定名称列表构造，并“按名称”取值，避免错位/越界
  idx_names <- sprintf("e_i%d", 0:4)
  
  ek_list <- setNames(
    lapply(idx_names, function(nm)
      if (nm %in% names(eng_kcal)) eng_kcal[[nm]] else rep(NA_real_, nrow(eng_dt))),
    idx_names
  )
  
  v_list <- setNames(
    lapply(idx_names, function(nm)
      if (nm %in% names(valid_e))  valid_e[[nm]] else rep(FALSE, nrow(eng_dt))),
    idx_names
  )
  
  R <- matrix(NA_real_, nrow(eng_dt), 5L)
  for (j in seq_along(idx_names)) {
    nm <- idx_names[j]
    f  <- f_list[[j]]          # 第 j 个食物实例：i0..i4
    e  <- ek_list[[nm]]        # 按“名称”抓对应 e_i*
    v  <- v_list[[nm]]
    ok <- is.finite(f) & is.finite(e) & v
    if (sum(ok) >= 30L) R[ok, j] <- residual_adjust(f[ok], e[ok])
  }
  ## （替换结束）
  resid_mean <- as.numeric(rowMeans(R, na.rm = TRUE))
  
  # 实例内密度法
  D <- matrix(NA_real_, nrow(eng_dt), 5L)
  for (j in 1:5) {
    f <- f_list[[j]]; ek <- ek_list[[j]]; v <- v_list[[j]]
    ok <- is.finite(f) & is.finite(ek) & v
    if (any(ok)) D[ok, j] <- f[ok] / (ek[ok] / 1000)
  }
  
  dens_mean <- as.numeric(rowMeans(D, na.rm = TRUE))
  raw_mean <- as.numeric(rowMeans(do.call(cbind, f_list), na.rm = TRUE))
  scores_raw[[ base ]] <- raw_mean
  
  # 收集
  scores_resid[[ base ]] <- resid_mean
  scores_dens[[  base ]] <- dens_mean
  # 释放当前 base 的临时数据
  rm(food_dt, f_list, ek_list, v_list); if (i %% 4 == 0) gc()
  
  setTxtProgressBar(pb, i) # 用当前循环次数 i 更新进度条
}

close(pb) # 关闭进度条
X_resid <- as.data.table(scores_resid); X_dens <- as.data.table(scores_dens)
X_resid[, eid := eng_dt$eid]
X_dens[,  eid := eng_dt$eid]

# 预处理统计（稳健列选）
nn   <- function(v) sum(is.finite(v))
pcnt <- function(v) round(100*mean(is.finite(v)), 2)

cols_resid <- setdiff(names(X_resid), "eid")
cols_dens  <- setdiff(names(X_dens),  "eid")

stats <- data.table(
  var       = cols_resid,
  nn_resid  = sapply(X_resid[, ..cols_resid], nn),
  nn_dens   = sapply(X_dens[,  ..cols_dens ], nn),
  pct_resid = sapply(X_resid[, ..cols_resid], pcnt),
  pct_dens  = sapply(X_dens[,  ..cols_dens ], pcnt)
)
fwrite(stats, file.path(INT, "diet_groups_preproc_stats.csv"))

train_idx <- core$eid[ core$n_webq_valid >= 2 ]

# ---- 数据转换（原地修改以节省内存） ----
# 合并数据
X <- merge(X_resid, core[, .(eid, n_webq_valid)], by="eid", all.x=TRUE)
rm(X_resid, core); gc() # 合并后立即释放不再需要的 X_resid 和 core

# 定义需要转换的列
cols_to_transform <- setdiff(names(X), c("eid", "n_webq_valid"))
train_mask <- X$eid %in% train_idx

# 使用 for 循环和 `:=` 进行原地转换，避免创建大型副本
for (col in cols_to_transform) {
  # 提取向量并转换
  y <- log1p(pmax(X[[col]], 0))
  
  # 仅在训练集上计算均值和标准差
  ok_tr <- is.finite(y) & train_mask
  
  # 如果训练集数据不足，则整列设为 NA
  if (sum(ok_tr) < 30L) {
    X[, (col) := NA_real_]
    next # 继续处理下一列
  }
  
  mu <- mean(y[ok_tr])
  sg <- sd(y[ok_tr])
  
  # 如果无法标准化，则整列设为 NA
  if (!is.finite(sg) || sg == 0) {
    X[, (col) := NA_real_]
  } else {
    # 计算 z-score 并替换原始列
    z <- (y - mu) / sg
    z[!is.finite(y)] <- NA_real_
    X[, (col) := z] # `:=` 在此实现原地修改，无内存拷贝
  }
}
# 仅在数值的食物组列上筛选（排除 eid / n_webq_valid）
cols_numeric <- setdiff(names(X), c("eid","n_webq_valid"))

keep_var <- vapply(X[, ..cols_numeric], function(v){
  v <- as.numeric(v); ok <- is.finite(v)
  if (mean(ok) < 0.10) return(FALSE)
  vv <- var(v[ok]); is.finite(vv) && vv > 0
}, logical(1))

keep_cols <- cols_numeric[keep_var]
Xz <- X[, ..keep_cols]

# 训练集子集 & 行级“完整值”过滤（去除 NA/Inf）
X_train_raw <- X[X$eid %in% train_idx, ..keep_cols] # 先选出训练集的行和列
ok_row  <- rowSums(!is.finite(as.matrix(X_train_raw))) == 0
X_train <- X_train_raw[ok_row]
mat     <- as.matrix(X_train)

# PCA + Varimax（k 可由 Scree/累计解释度选，默认取 3）
pc  <- prcomp(mat, center=FALSE, scale.=FALSE)
ve  <- pc$sdev^2 / sum(pc$sdev^2)
cum <- cumsum(ve)
k   <- which(cum >= 0.60)[1]; if (is.na(k) || k < 2) k <- 3L
cat(sprintf("Diet PCA: k=%d | cumulative explained variance=%.2f%%\n", k, 100*cum[k]))
L0  <- pc$rotation[, 1:k, drop=FALSE]
vr  <- varimax(L0)
L   <- L0 %*% vr$rotmat   # 旋转载荷
# 全体个体的打分：先得到未旋转得分，再右乘旋转矩阵
full_mat <- as.matrix(X[, ..keep_cols]) # 显式使用 keep_cols 保证与训练时一致
S0  <- full_mat %*% L0
S   <- S0 %*% vr$rotmat   # 旋转后的个体得分
colnames(S) <- paste0("diet_PC", 1:k)

scores <- data.table(eid = X$eid, S)
fwrite(scores, file.path(PROC, "diet_pca_scores.tsv"), sep = "\t")

# 变量名（行名）才是食物组 base；若缺失，回退到 Xz 的列名
if (is.null(rownames(L))) rownames(L) <- names(Xz)
loadings <- data.table(foodgroup_base = rownames(L), as.data.frame(L))
fwrite(loadings, file.path(INT, "diet_pca_loadings.csv"))

cat("Step4A (Diet PCA) done.\n")
# ======================= >>>> 入内存清理代码 START <<<< =======================
cat("\n[INFO] Diet PCA part finished. Cleaning up memory before starting NMR QC...\n")
# 罗列出Diet PCA部分创建的所有不再需要的大型对象
objects_to_remove <- c(
  "core", "fg_dict", "fg_inst", "hdr2", "dt2", "eng_mat", "eng_kcal", "valid_e", 
  "scores_resid", "scores_dens", "scores_raw", "X_resid", "X_dens", "X", "Xz", 
  "flt", "Dz", "X_train", "X_full", "mat", "pc", "L0", "vr", "L", "S0", "S", 
  "scores", "loadings", "meta"
)
objects_to_remove <- c(objects_to_remove, "food_all")
# 使用 rm() 删除这些对象，并用 gc() 触发垃圾回收
rm(list = objects_to_remove[objects_to_remove %in% ls()])
gc()

cat("[INFO] Memory cleanup complete.\n\n")
# ======================= >>>> 内存清理代码 END <<<< =========================
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
  library(glue)
})

# -------- 0) 配置（相对路径，兼容 Step2/3） --------
suppressPackageStartupMessages({
  library(data.table); library(glue)
})
ROOT <- getwd()
RAW  <- file.path(ROOT, "01_raw_data")
PROC <- file.path(ROOT, "04_processed_data")
INT  <- file.path(ROOT, "03_intermediate_data")
QC_DIR   <- file.path(INT, "qc")
DIAG_DIR <- file.path(INT, "diagnostics", "qc_final")
dir.create(DIAG_DIR, showWarnings=FALSE, recursive=TRUE)

# 优先使用 Step2 保存的 QC 规则；若没有再回退 reference
qc_paths <- c(file.path(INT, "qc_codebook.csv"),
              file.path(RAW, "reference", "qc_policy_2310.csv"))
qc_path  <- qc_paths[file.exists(qc_paths)][1]
if (is.na(qc_path)) warning("QC policy not found; proceed with defaults.")


# 参数
LOQ_EXCLUDE_THRESHOLD <- 40  # ≥40% LOQ的代谢物排除
LOQ_CAUTION_THRESHOLD <- 20  # 20-40% LOQ的代谢物标记

# 开始记录
log_file <- file.path(LOGD, glue("step4_final_log_{format(Sys.time(), '%Y%m%d_%H%M%S')}.txt"))


sink(log_file, split=TRUE)

cat("========================================\n")
cat("Step4 最终完整版 - NMR QC Pipeline\n")
cat("========================================\n")
cat("开始时间:", as.character(Sys.time()), "\n\n")

# -------- 1) 读取NMR数据 --------
cat("[1] 读取NMR数据...\n")

nmr_file <- file.path(RAW, "NMR metabolomics.csv")
# qc_file <- file.path(RAW, "NMR metabolomics QC indicators.csv") 未使用，暂时保留

# 读取头信息
nmr_hdr <- names(fread(nmr_file, nrows=0))
met_cols <- grep("^p23[4-6]\\d{2}_i0$", nmr_hdr, value=TRUE)
cat(sprintf("  识别到%d个代谢物列\n", length(met_cols)))

# -------- 2) 识别有效样本 --------
cat("\n[2] 识别有效NMR样本...\n")

# 直接读取完整 i0 列，然后基于全列判定有效样本（防止“前20列全缺”的误剔除）
nmr_data <- fread(nmr_file, select = c("eid", met_cols))
nmr_data[, eid := as.character(eid)]
row_nonmiss <- rowSums(!is.na(nmr_data[, ..met_cols]))
valid_eids  <- nmr_data$eid[row_nonmiss > 0]
nmr_data    <- nmr_data[eid %in% valid_eids]


cat(sprintf("  总样本: %d\n", nrow(nmr_data)))
cat(sprintf("  有效样本: %d (%.1f%%)\n", 
            length(valid_eids), 100*length(valid_eids)/nrow(nmr_data)))
cat(sprintf("  数据维度: %d行 × %d列\n", nrow(nmr_data), ncol(nmr_data)))

# -------- 4) LOQ处理（基于mask_index） --------
cat("\n[4] LOQ处理...\n")

# 读取完整的LOQ掩蔽索引
mask_index_file <- file.path(QC_DIR, "loq_mask_index_i0.rds")

if(!file.exists(mask_index_file)) {
  stop("LOQ mask_index 缺失：", mask_index_file,
       "\n请先生成 mask_index（否则严格/标准 LOQ 统计将不可信）。")
}

mask_index <- readRDS(mask_index_file)
# 计算LOQ影响并分类
loq_impact <- data.frame()
for(met in names(mask_index)) {
  if(met %in% names(nmr_data)) {
    present_nonNA_eids <- nmr_data$eid[is.finite(nmr_data[[met]])]
    n_loq  <- length(intersect(as.character(mask_index[[met]]), present_nonNA_eids))
    n_total <- length(present_nonNA_eids)
    pct_loq <- 100 * n_loq / max(n_total, 1)
    
    category <- case_when(
      pct_loq >= LOQ_EXCLUDE_THRESHOLD ~ "exclude",
      pct_loq >= LOQ_CAUTION_THRESHOLD ~ "caution",
      pct_loq >= 5 ~ "minor",
      TRUE ~ "negligible"
    )
    
    loq_impact <- rbind(loq_impact, data.frame(
      metabolite = met,
      n_loq = n_loq,
      n_total = n_total,
      pct_loq = pct_loq,
      category = category,
      stringsAsFactors = FALSE
    ))
  }
}

# 显示LOQ影响统计
cat("\nLOQ影响分类:\n")
loq_summary <- table(loq_impact$category)
print(loq_summary)

# 识别要排除和标记的代谢物
exclude_mets <- loq_impact$metabolite[loq_impact$category == "exclude"]
caution_mets <- loq_impact$metabolite[loq_impact$category == "caution"]

cat(sprintf("\n排除（≥%d%% LOQ）: %d个代谢物\n", 
            LOQ_EXCLUDE_THRESHOLD, length(exclude_mets)))
if(length(exclude_mets) > 0 && length(exclude_mets) <= 10) {
  cat("  ", paste(exclude_mets, collapse=", "), "\n")
}

cat(sprintf("标记（%d-%d%% LOQ）: %d个代谢物\n", 
            LOQ_CAUTION_THRESHOLD, LOQ_EXCLUDE_THRESHOLD, length(caution_mets)))

# -------- 5) 应用LOQ掩蔽 --------
cat("\n[5] 应用LOQ掩蔽...\n")

n_masked_total <- 0
for(met in names(mask_index)) {
  if(met %in% names(nmr_data)) {
    masked_eids <- as.character(mask_index[[met]])
    rows_to_mask <- which(nmr_data$eid %in% masked_eids)
    
    if(length(rows_to_mask) > 0) {
      set(nmr_data, i=rows_to_mask, j=met, value=NA)
      n_masked_total <- n_masked_total + length(rows_to_mask)
    }
  }
}

cat(sprintf("  共掩蔽%d个LOQ值\n", n_masked_total))
cat(sprintf("  占总数据点: %.2f%%\n", 
            100*n_masked_total/(nrow(nmr_data)*(ncol(nmr_data)-1))))

# -------- 6) 创建不同QC级别的数据集 --------
cat("\n[6] 生成不同QC级别数据集...\n")

# 严格版：排除所有exclude和caution代谢物
keep_cols_strict <- setdiff(names(nmr_data), c(exclude_mets, caution_mets))
nmr_strict <- nmr_data[, keep_cols_strict, with=FALSE]

# 标准版：只排除exclude代谢物（推荐）
keep_cols_standard <- setdiff(names(nmr_data), exclude_mets)
nmr_standard <- nmr_data[, keep_cols_standard, with=FALSE]

# 完整版：保留所有代谢物（用于敏感性分析）
nmr_complete <- nmr_data

cat(sprintf("  严格版: %d代谢物（排除≥%d%%）\n", 
            ncol(nmr_strict)-1, LOQ_CAUTION_THRESHOLD))
cat(sprintf("  标准版: %d代谢物（排除≥%d%%）\n", 
            ncol(nmr_standard)-1, LOQ_EXCLUDE_THRESHOLD))
cat(sprintf("  完整版: %d代谢物（保留所有）\n", 
            ncol(nmr_complete)-1))

# -------- 7) 计算最终缺失率统计 --------
cat("\n[7] 计算最终缺失率...\n")

missing_stats <- data.frame()
check_cols <- setdiff(names(nmr_standard), "eid")

for(met in check_cols[1:min(50, length(check_cols))]) {
  n_missing <- sum(is.na(nmr_standard[[met]]))
  pct_missing <- 100 * n_missing / nrow(nmr_standard)
  
  missing_stats <- rbind(missing_stats, data.frame(
    metabolite = met,
    n_missing = n_missing,
    pct_missing = pct_missing
  ))
}

cat(sprintf("\n标准版缺失率统计（抽样50个）:\n"))
cat(sprintf("  平均: %.2f%%\n", mean(missing_stats$pct_missing)))
cat(sprintf("  中位数: %.2f%%\n", median(missing_stats$pct_missing)))
cat(sprintf("  最大: %.2f%%\n", max(missing_stats$pct_missing)))

# -------- 8) 保存输出 --------
cat("\n[8] 保存数据集...\n")

# 主要输出（推荐使用）
saveRDS(nmr_standard, file.path(PROC, "nmr_after_qc_final.rds"))
cat("  主输出: nmr_after_qc_final.rds\n")

# 其他级别
saveRDS(nmr_strict, file.path(PROC, "nmr_after_qc_strict.rds"))
saveRDS(nmr_complete, file.path(PROC, "nmr_after_qc_complete.rds"))
cat("  其他级别已保存\n")

# -------- 9) 生成元数据和报告 --------
cat("\n[9] 生成QC报告...\n")

# 元数据
metadata <- list(
  processing_date = Sys.time(),
  n_samples = nrow(nmr_standard),
  n_metabolites = list(
    original = length(met_cols),
    strict = ncol(nmr_strict) - 1,
    standard = ncol(nmr_standard) - 1,
    complete = ncol(nmr_complete) - 1
  ),
  excluded_metabolites = exclude_mets,
  caution_metabolites = caution_mets,
  loq_summary = as.list(loq_summary),
  parameters = list(
    loq_exclude_threshold = LOQ_EXCLUDE_THRESHOLD,
    loq_caution_threshold = LOQ_CAUTION_THRESHOLD
  )
)

saveRDS(metadata, file.path(DIAG_DIR, "qc_metadata.rds"))

# LOQ影响报告
if(nrow(loq_impact) > 0) {
  loq_impact <- loq_impact[order(-loq_impact$pct_loq),]
  write.csv(loq_impact, file.path(DIAG_DIR, "loq_impact_final.csv"), row.names=FALSE)
}

# 缺失率报告
write.csv(missing_stats, file.path(DIAG_DIR, "missing_rates_final.csv"), row.names=FALSE)

# 文本报告
report_file <- file.path(DIAG_DIR, "qc_report_final.txt")
sink(report_file)
cat("=====================================\n")
cat("1. 样本统计\n")
cat(sprintf("   原始样本: 502,157\n"))
cat(sprintf("   有NMR数据: %d (%.1f%%)\n", 
            length(valid_eids), 100*length(valid_eids)/502157))
cat(sprintf("   最终保留: %d\n\n", nrow(nmr_standard)))

cat("2. 代谢物统计\n")
cat(sprintf("   原始: %d\n", length(met_cols)))
cat(sprintf("   排除（LOQ≥%d%%）: %d\n", LOQ_EXCLUDE_THRESHOLD, length(exclude_mets)))
if(length(exclude_mets) > 0) {
  cat(sprintf("     %s\n", paste(exclude_mets, collapse=", ")))
}
cat(sprintf("   警告（LOQ %d-%d%%）: %d\n", 
            LOQ_CAUTION_THRESHOLD, LOQ_EXCLUDE_THRESHOLD, length(caution_mets)))
cat(sprintf("   最终（标准版）: %d\n\n", ncol(nmr_standard)-1))

cat("3. LOQ处理\n")
cat(sprintf("   受影响代谢物: %d\n", nrow(loq_impact)))
cat(sprintf("   总掩蔽值: %d\n", n_masked_total))
cat(sprintf("   平均LOQ率: %.2f%%\n\n", mean(loq_impact$pct_loq)))
cat("4. 数据质量\n")
cat(sprintf("   平均缺失率: %.2f%%\n", mean(missing_stats$pct_missing)))
cat(sprintf("   中位缺失率: %.2f%%\n\n", median(missing_stats$pct_missing)))

sink()

# 恢复输出
sink()

cat("\nQC报告已生成:", report_file, "\n")

# -------- 10) 最终验证 --------
cat("\n[10] 最终验证...\n")

# 验证排除是否正确
if(length(exclude_mets) > 0) {
  test_met <- exclude_mets[1]
  if(test_met %in% names(nmr_complete) && !(test_met %in% names(nmr_standard))) {
    cat(sprintf("  ✓ %s已从标准版排除\n", test_met))
  }
}

# 验证LOQ掩蔽
if(length(mask_index) > 0) {
  test_met2 <- names(mask_index)[1]
  if(test_met2 %in% names(nmr_standard)) {
    test_eids <- mask_index[[test_met2]][1:min(10, length(mask_index[[test_met2]]))]
    test_rows <- which(nmr_standard$eid %in% as.character(test_eids))
    if(length(test_rows) > 0) {
      n_na <- sum(is.na(nmr_standard[[test_met2]][test_rows]))
      cat(sprintf("  ✓ LOQ掩蔽验证: %d/%d已设为NA\n", n_na, length(test_rows)))
    }
  }
}
while (sink.number() > 0) {
  sink()
}
cat("\n========================================\n")
cat("Step4完成！\n")
cat("========================================\n") 

##### <<< END Step4.2.R <<< #####


##### >>> BEGIN Step5.1.R >>> #####

#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table); library(glue); library(broom)
})

# --------------------- PATHS ---------------------
ROOT <- getwd()
PROC <- file.path(ROOT, "04_processed_data")
RESU <- file.path(ROOT, "05_results", "aim2a_linear")
dir.create(RESU, recursive = TRUE, showWarnings = FALSE)

logf <- file.path(ROOT, "logs",
                  glue("step5_log_{format(Sys.time(), '%Y%m%d_%H%M%S')}.txt"))
sink(logf, split = TRUE)
cat("========================================\n",
    "Step5 — MWAS (fibre × PA/SB; diet PCA as covariates)\n",
    "========================================\n", sep = "")
cat("Started at:", as.character(Sys.time()), "\n\n")

# ---------- LOAD ----------
core <- fread(file.path(PROC, "step3_core.tsv"), sep = "\t", showProgress = FALSE)
core[, eid := as.character(eid)]

nmr  <- readRDS(file.path(PROC, "nmr_after_qc_final.rds"))
setDT(nmr); nmr[, eid := as.character(eid)]
met_cols <- grep("^p23[4-6]\\d{2}_i0$", names(nmr), value = TRUE)

pcs_path <- file.path(PROC, "diet_pca_scores.tsv")
if (!file.exists(pcs_path)) {
  cat("WARN: diet_pca_scores.tsv not found; will proceed without diet PCs.\n")
}
kPC <- 0L; pcs <- NULL
if (file.exists(pcs_path)) {
  pcs <- fread(pcs_path, sep = "\t", showProgress = FALSE)[, eid := as.character(eid)]
  kPC <- sum(grepl("^diet_PC\\d+$", names(pcs)))
}

# ---------- ANALYTIC SET ----------
AN <- core[n_webq_valid >= 2]
DT <- merge(AN, nmr[, c("eid", met_cols), with = FALSE], by = "eid", all.x = TRUE)
rm(nmr); gc()

# ---------- DERIVED COVARIATES ----------
z <- function(x) { x <- as.numeric(x); (x - mean(x, na.rm=TRUE)) / sd(x, na.rm=TRUE) }
if ("pa_total_METmin" %in% names(DT)) DT[, pa_total_METmin_z := z(log1p(pa_total_METmin))]
for (v in c("tv_h","pc_h","drive_h")) if (v %in% names(DT)) DT[, (paste0(v,"_z")) := z(get(v))]
if (kPC > 0L) DT <- merge(DT, pcs, by = "eid", all.x = TRUE)

### >>> PATCH START: define SB composite (sb_total_h, sb_total_h_z) >>>
# --- SB 复合（小时/天）：tv_h + pc_h + drive_h；对缺失稳健处理 ---
if (any(c("tv_h","pc_h","drive_h") %in% names(DT))) {
  DT[, sb_total_h := {
    X <- cbind(tv_h = DT$tv_h, pc_h = DT$pc_h, drive_h = DT$drive_h)
    s <- rowSums(X, na.rm = TRUE)
    all_na <- rowSums(!is.na(X)) == 0
    s[all_na] <- NA_real_
    s
  }]
  DT[, sb_total_h_z := z(sb_total_h)]
}
### <<< PATCH END: define SB composite (sb_total_h, sb_total_h_z) <<<

# Categorical encodings (robust)
if ("sex" %in% names(DT))          DT[, sex := factor(sex, levels = c(0,1), labels = c("female","male"))]
if ("smoking" %in% names(DT))      DT[, smoking := factor(smoking, levels = c("Never","Previous","Current"))]
if ("alcohol_freq" %in% names(DT)) DT[, alcohol_freq := factor(alcohol_freq, levels = 1:6)]
if ("diabetes" %in% names(DT))     DT[, diabetes := factor(diabetes, levels = c(0,1))]

# ---------- MODEL SPECS ----------
EXPOSURES <- intersect(c("fibre_resid_z","fibre_per_1000kcal","fibre_g"), names(DT))
TRANSFORM <- "rin"  # or "log1p"

BASE <- c("age","sex","bmi","smoking","alcohol_freq","diabetes")
PCS  <- if (kPC > 0) paste0("diet_PC", 1:kPC) else character(0)
PAZ  <- intersect(c("pa_total_METmin_z","tv_h_z","pc_h_z","drive_h_z"), names(DT))

MODELS <- list(
  M1 = BASE,
  M2 = unique(c(BASE, PCS)),
  M3 = unique(c(BASE, PCS, "ethnicity","education","income","deprivation","n_webq_valid")),
  M4 = unique(c(BASE, PCS, "ethnicity","education","income","deprivation", PAZ))
)

rin <- function(x){
  r <- rank(x, ties.method = "average", na.last = "keep")
  n <- sum(is.finite(x))
  qnorm((r - 0.5)/n)
}
transform_y <- function(x, method = TRANSFORM){
  x <- as.numeric(x)
  if (identical(method, "rin")) return(rin(x))
  if (identical(method, "log1p")) return(log1p(pmax(x,0)))
  x
}
# ---------- FIT HELPERS (no model.matrix; cc on a small data.frame) ----------
make_data <- function(y, covs, expo, add_energy, with_inter = FALSE){
  cols <- unique(c("eid", y, expo, covs, if (add_energy) "energy_kcal", "pa_total_METmin_z"))
  cols <- intersect(cols, names(DT))
  D <- copy(DT[, ..cols])
  ytx <- paste0(y, "__tx")
  D[, (ytx) := transform_y(D[[y]], TRANSFORM)]
  if (with_inter && all(c(expo,"pa_total_METmin_z") %in% names(D))) {
    D[, expo_star_pa := get(expo) * pa_total_METmin_z]
  }
  rhs <- c(expo, covs, if (add_energy) "energy_kcal", if (with_inter) c("pa_total_METmin_z","expo_star_pa"))
  cc <- complete.cases(D[, c(ytx, rhs), with = FALSE])
  list(D = D[cc], ytx = ytx)
}

fit_one <- function(y, expo, covs, add_energy = FALSE, with_inter = FALSE){
  dd <- make_data(y, covs, expo, add_energy, with_inter)
  if (nrow(dd$D) < 2000L) return(NULL)  # 安全阈值，避免奇异拟合
  rhs <- c(expo, covs, if (add_energy) "energy_kcal",
           if (with_inter) c("pa_total_METmin_z","expo_star_pa") else NULL)
  fml <- as.formula(paste(dd$ytx, "~", paste(rhs, collapse = " + ")))
  m <- lm(fml, data = dd$D)
  s <- broom::tidy(m)
  term_keep <- if (with_inter) "expo_star_pa" else expo
  row <- s[match(term_keep, s$term), ]
  if (!nrow(row)) return(NULL)
  data.table(
    context   = if (with_inter) "expo_x_PA" else "main",
    model     = NA_character_,  # 运行处填入
    transform = TRANSFORM,
    outcome   = y,
    exposure  = expo,
    beta      = row$estimate,
    std.error = row$std.error,
    statistic = row$statistic,
    p.value   = row$p.value,
    n         = nobs(m)
  )
}
### >>> PATCH START: add SB interaction fitters >>>
make_data_sb <- function(y, covs, expo, add_energy){
  # 仅挑必要列，避免内存放大
  cols <- unique(c("eid", y, expo, covs,
                   if (add_energy) "energy_kcal",
                   "sb_total_h_z"))
  cols <- intersect(cols, names(DT))
  D <- copy(DT[, ..cols])
  ytx <- paste0(y, "__tx")
  D[, (ytx) := transform_y(D[[y]], TRANSFORM)]
  # 交互项：expo × sb_total_h_z（并在 RHS 中同时包含 sb_total_h_z 主效应）
  if (all(c(expo, "sb_total_h_z") %in% names(D))) {
    D[, expo_star_sb := get(expo) * sb_total_h_z]
  }
  # 回归所需 RHS
  rhs <- c(expo, covs, if (add_energy) "energy_kcal", "sb_total_h_z", "expo_star_sb")
  cc <- complete.cases(D[, c(ytx, rhs), with = FALSE])
  list(D = D[cc], ytx = ytx)
}

fit_one_sb <- function(y, expo, covs, add_energy = FALSE){
  dd <- make_data_sb(y, covs, expo, add_energy)
  if (nrow(dd$D) < 2000L) return(NULL)  # 与主线一致的安全阈值
  rhs <- c(expo, covs, if (add_energy) "energy_kcal", "sb_total_h_z", "expo_star_sb")
  fml <- as.formula(paste(dd$ytx, "~", paste(rhs, collapse = " + ")))
  m <- lm(fml, data = dd$D)
  s <- broom::tidy(m)
  row <- s[match("expo_star_sb", s$term), ]
  if (!nrow(row)) return(NULL)
  data.table(
    context   = "expo_x_SB",
    model     = NA_character_,  # 运行处补齐
    transform = TRANSFORM,
    outcome   = y,
    exposure  = expo,
    beta      = row$estimate,
    std.error = row$std.error,
    statistic = row$statistic,
    p.value   = row$p.value,
    n         = nobs(m)
  )
}
### <<< PATCH END: add SB interaction fitters <<<

# ---------- MAIN (chunked RIN + fit) ----------
chunk_size <- 40L
RES <- list()

for (expo in EXPOSURES) {
  add_e <- identical(expo, "fibre_g") && ("energy_kcal" %in% names(DT))
  cat("\n========================================\n")
  cat("Exposure:", expo, "| add_energy:", add_e, "\n")
  
  expo_res <- list()
  for (mn in names(MODELS)) {
    covs <- intersect(MODELS[[mn]], names(DT))
    cat("  Model", mn, "with", length(covs), "covariates\n")
    
    # 主效应
    out_list <- list()
    for (i in seq(1L, length(met_cols), by = chunk_size)) {
      yset <- met_cols[i:min(i + chunk_size - 1L, length(met_cols))]
      r_chunk <- rbindlist(lapply(yset, function(y) fit_one(y, expo, covs, add_energy = add_e, with_inter = FALSE)), fill = TRUE)
      if (nrow(r_chunk)) { r_chunk[, model := mn]; out_list[[length(out_list) + 1L]] <- r_chunk }
      rm(r_chunk); gc()
    }
    res_main <- if (length(out_list)) rbindlist(out_list, use.names = TRUE, fill = TRUE) else data.table()
    if (nrow(res_main)) res_main[, p_fdr := p.adjust(p.value, method = "BH")]
    
    # 交互项（expo × pa_total_METmin_z）
    out_list <- list()
    for (i in seq(1L, length(met_cols), by = chunk_size)) {
      yset <- met_cols[i:min(i + chunk_size - 1L, length(met_cols))]
      r_chunk <- rbindlist(lapply(yset, function(y) fit_one(y, expo, covs, add_energy = add_e, with_inter = TRUE)), fill = TRUE)
      if (nrow(r_chunk)) { r_chunk[, model := mn]; out_list[[length(out_list) + 1L]] <- r_chunk }
      rm(r_chunk); gc()
    }
    res_int <- if (length(out_list)) rbindlist(out_list, use.names = TRUE, fill = TRUE) else data.table()
    if (nrow(res_int)) res_int[, p_fdr := p.adjust(p.value, method = "BH")]
    
    ### >>> PATCH START: add SB interaction block in main loop >>>
    # 交互项（expo × sb_total_h_z）
    out_list <- list()
    if ("sb_total_h_z" %in% names(DT)) {
      for (i in seq(1L, length(met_cols), by = chunk_size)) {
        yset <- met_cols[i:min(i + chunk_size - 1L, length(met_cols))]
        r_chunk <- rbindlist(
          lapply(yset, function(y) fit_one_sb(y, expo, covs, add_energy = add_e)),
          fill = TRUE
        )
        if (nrow(r_chunk)) { r_chunk[, model := mn]; out_list[[length(out_list) + 1L]] <- r_chunk }
        rm(r_chunk); gc()
      }
    }
    res_int_sb <- if (length(out_list)) rbindlist(out_list, use.names = TRUE, fill = TRUE) else data.table()
    if (nrow(res_int_sb)) res_int_sb[, p_fdr := p.adjust(p.value, method = "BH")]
    
    # 合并三个分支
    expo_res[[mn]] <- rbindlist(list(res_main, res_int, res_int_sb), use.names = TRUE, fill = TRUE)
    ### <<< PATCH END: add SB interaction block in main loop <<<
    
  }
  RES[[expo]] <- rbindlist(expo_res, use.names = TRUE, fill = TRUE)
}

ALL <- rbindlist(RES, use.names = TRUE, fill = TRUE)
setorder(ALL, exposure, model, context, outcome)

# ---------- OUTPUT ----------
fwrite(ALL, file.path(RESU, "all_associations.csv"))
saveRDS(ALL, file.path(RESU, "all_associations.rds"))
cat("\n========================================\n")
cat("DONE. Results written to 05_results/aim2a_linear/\n")
cat("========================================\n")

sink()
cat("Full log:", logf, "\n")
 

##### <<< END Step5.1.R <<< #####


##### >>> BEGIN Step5_results_postproc.R >>> #####

#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table); library(glue)
})

# --------------------- PATHS ---------------------
ROOT <- getwd()
PROC <- file.path(ROOT, "04_processed_data")
INT  <- file.path(ROOT, "03_intermediate_data")
RES0 <- file.path(ROOT, "05_results", "aim2a_linear")
OUTD <- file.path(RES0, "results_postproc")

dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)

# --------------------- INPUTS --------------------
resf   <- file.path(RES0, "all_associations.csv")                # Step5 主结果（必须）
dictf  <- file.path(INT,  "nmr_biomarker_dictionary.csv")        # Step2 导出的NMR字典（可选但强烈建议）
pf_sum <- file.path(INT,  "preflight_nobs_summary.csv")          # 预检统计（可选）
pf_nm  <- file.path(INT,  "preflight_nobs_by_model_per_metabolite.csv") # 预检逐指标 n（可选）

stopifnot(file.exists(resf))

# --------------------- LOAD ----------------------
res <- fread(resf)
setDT(res)

# 关键列检查（容错：列名差异会直接报错，便于及时纠正）
must_cols <- c("outcome","exposure","model","context","beta","std.error","statistic","p.value")
missing   <- setdiff(must_cols, names(res))
if (length(missing)) stop("all_associations.csv 缺少列: ", paste(missing, collapse=", "))

# outcome 去掉 RIN 后缀，得到 'p23xxx_i0' 形态
res[, metabolite := sub("__tx$", "", outcome)]

# 数值列统一为 numeric
num_cols <- intersect(c("beta","std.error","statistic","p.value","p_fdr","n"), names(res))
if (length(num_cols)) {
  res[, (num_cols) := lapply(.SD, function(x) suppressWarnings(as.numeric(x))), .SDcols = num_cols]
}

# ----------------- 分层重算FDR（与Step5统计口径对齐） -----------------
# 口径：按 (context, exposure, model) 分组做 Benjamini–Hochberg
res[, p_fdr_cem := {
  p <- p.value
  if (sum(is.finite(p)) > 0) p.adjust(p, method = "BH") else NA_real_
}, by = .(context, exposure, model)]

# 同口径 Bonferroni（可作为严格阈值参考）
res[, p_bonf_cem := {
  p <- p.value
  if (sum(is.finite(p)) > 0) pmin(1, p * .N) else NA_real_
}, by = .(context, exposure, model)]

# 衍生列：-log10p / -log10q / 方向
res[, neglog10p := -log10(p.value)]
res[, neglog10q := -log10(p_fdr_cem)]
res[, direction := fifelse(is.finite(beta) & beta > 0, "positive",
                           fifelse(is.finite(beta) & beta < 0, "negative", NA_character_))]

# --------------------- NMR 字典合并（可选） ---------------------
res_ann <- copy(res)
if (file.exists(dictf)) {
  dict <- fread(dictf)
  setDT(dict); setnames(dict, tolower(names(dict)))
  # 构造可合并的 metabolite 键
  if (!"metabolite" %in% names(dict)) {
    if ("example_var" %in% names(dict)) {
      dict[, metabolite := {
        x <- as.character(example_var)
        x <- sub("_a\\d+$", "", x)
        x <- sub("_i\\d+$", "", x)
        paste0(x, "_i0")
      }]
    }
    if (!"metabolite" %in% names(dict) && "field_id_num" %in% names(dict)) {
      dict[, metabolite := paste0("p", field_id_num, "_i0")]
    }
  }
  keep <- intersect(c("metabolite","field_id","field_id_num",
                      "nmr_name_en","nmr_name_cn","nmr_cat_top","nmr_cat_detail","short_code","label_short","unit_final"),
                    names(dict))
  if (!"metabolite" %in% names(dict)) {
    warning("NMR 字典未能构造 'metabolite' 键，跳过注释合并。")
  } else {
    res_ann <- merge(res, unique(dict[, ..keep]), by = "metabolite", all.x = TRUE)
  }
}

# -------------------- 汇总表：各层级显著性计数 --------------------
res_ann[, sig_q05 := is.finite(p_fdr_cem) & p_fdr_cem < 0.05]
res_ann[, sig_q10 := is.finite(p_fdr_cem) & p_fdr_cem < 0.10]

# （1）按 (context, exposure, model) 的总体计数
summary_by_group <- res_ann[, .(
  tests      = .N,
  n_sig_q05  = sum(sig_q05, na.rm = TRUE),
  n_sig_q10  = sum(sig_q10, na.rm = TRUE),
  n_up_q05   = sum(sig_q05 & direction == "positive", na.rm = TRUE),
  n_dn_q05   = sum(sig_q05 & direction == "negative", na.rm = TRUE),
  med_p      = if (sum(is.finite(p.value))   > 0) as.numeric(median(p.value,   na.rm = TRUE)) else NA_real_,
  med_q_bh   = if (sum(is.finite(p_fdr_cem)) > 0) as.numeric(median(p_fdr_cem, na.rm = TRUE)) else NA_real_,
  med_n      = if ("n" %in% names(res_ann))        as.integer(median(n, na.rm = TRUE))        else NA_integer_
), by = .(context, exposure, model)]

# （2）若字典有上位类别，则再按通路汇总
summary_by_category <- NULL
if ("nmr_cat_top" %in% names(res_ann)) {
  summary_by_category <- res_ann[, .(
    tests     = .N,
    n_sig_q05 = sum(sig_q05, na.rm = TRUE),
    n_sig_q10 = sum(sig_q10, na.rm = TRUE)
  ), by = .(context, exposure, model, nmr_cat_top)]
}

# （3）各组 Top 10（按 p_fdr_cem 升序）
top_hits <- res_ann[order(p_fdr_cem)][sig_q05 == TRUE,
                                      head(.SD, 10L),
                                      by = .(context, exposure, model)]

# -------------------- 用于 Step6 的“火山图就绪数据” --------------------
mkfname <- function(expo, mdl, ctx)
  file.path(OUTD, sprintf("volcano_%s_%s_%s.csv",
                          expo, mdl, gsub("[^A-Za-z0-9]+","_", ctx)))
grp <- unique(res_ann[, .(exposure, model, context)])
# NEW: 长表收集器（仅行绑定；不改变原有逐文件写出）
  volcano_cols <- intersect(
      c("metabolite","outcome","beta","std.error","p.value",
             "p_fdr_cem","p_bonf_cem","neglog10p","neglog10q","direction","n",
             "nmr_name_en","nmr_name_cn","nmr_cat_top","nmr_cat_detail","unit_final"),
      names(res_ann)
    )
vol_all <- vector("list", nrow(grp))

for (i in seq_len(nrow(grp))) {
  e <- grp$exposure[i]; m <- grp$model[i]; cctx <- grp$context[i]
  dd <- res_ann[exposure == e & model == m & context == cctx]
  fwrite(dd[, .(metabolite, outcome, beta, std.error, p.value,
                p_fdr_cem, p_bonf_cem, neglog10p, neglog10q, direction,
                n, nmr_name_en, nmr_name_cn, nmr_cat_top, nmr_cat_detail, unit_final)],
         mkfname(e, m, cctx))
    # NEW: 收集合并用切片（不重算任何统计量）
      dd2 <- dd[, ..volcano_cols]
    if (nrow(dd2)) {
        dd2[, `:=`(exposure = e, model = m, context = cctx)]
        vol_all[[i]] <- dd2
      }
}
# NEW: 绑定并追加写出（与原输出并存；不改 manifest）
  vol_all <- Filter(Negate(is.null), vol_all)
if (length(vol_all)) {
    VOL <- data.table::rbindlist(vol_all, use.names = TRUE, fill = TRUE)
    if (nrow(VOL)) {
        data.table::setcolorder(VOL, c("exposure","model","context", volcano_cols))
        data.table::fwrite(VOL, file.path(OUTD, "volcano_long.csv"))
        saveRDS(VOL, file.path(OUTD, "volcano_long.rds"))
      }
  }
# -------------------- 预检 nobs 的镜像备份（可选） --------------------
if (file.exists(pf_sum)) fwrite(fread(pf_sum), file.path(OUTD, "preflight_nobs_summary_copy.csv"))
if (file.exists(pf_nm))  fwrite(fread(pf_nm),  file.path(OUTD, "preflight_nobs_by_model_per_metabolite_copy.csv"))

# -------------------- 输出清单（供 Step6 读取） --------------------
manifest <- data.table(
  artifact = c("results_raw",
               "results_annot_fdr_rds", "results_annot_fdr_csv",
               "summary_by_group", "summary_by_category", "top_hits"),
  path = c(
    resf,
    file.path(OUTD, "all_associations_annotated_fdr.rds"),
    file.path(OUTD, "all_associations_annotated_fdr.csv"),
    file.path(OUTD, "summary_counts_by_group.csv"),
    if (!is.null(summary_by_category)) file.path(OUTD, "summary_counts_by_category.csv") else NA_character_,
    file.path(OUTD, "top_hits_by_group.csv")
  )
)

# 过滤 NA/空路径，保证 Step6 读 manifest 时不会拿到不存在的文件
manifest <- manifest[!is.na(path) & nzchar(path)]

fwrite(manifest, file.path(OUTD, "results_manifest.csv"))

# -------------------- 写出所有产物 --------------------
fwrite(res_ann,            file.path(OUTD, "all_associations_annotated_fdr.csv"))
saveRDS(res_ann,           file.path(OUTD, "all_associations_annotated_fdr.rds"))
fwrite(summary_by_group,   file.path(OUTD, "summary_counts_by_group.csv"))
if (!is.null(summary_by_category)) fwrite(summary_by_category, file.path(OUTD, "summary_counts_by_category.csv"))
fwrite(top_hits,           file.path(OUTD, "top_hits_by_group.csv"))
fwrite(manifest,           file.path(OUTD, "results_manifest.csv"))

cat("\n[Step5.9] Post-processing complete.\n")
cat("Outputs under: ", OUTD, "\n") 

##### <<< END Step5_results_postproc.R <<< #####


##### >>> BEGIN Study Population Audit.R >>> #####

#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table); library(glue)
})

# ===================== PATHS & OUTPUT DIRS =====================
ROOT <- getwd()
RAW   <- file.path(ROOT, "01_raw_data")
INT   <- file.path(ROOT, "03_intermediate_data")
PROC  <- file.path(ROOT, "04_processed_data")
RES5  <- file.path(ROOT, "05_results", "aim2a_linear")
DIAG  <- file.path(RES5, "diagnostics", "study_population_audit")
dir.create(DIAG, recursive = TRUE, showWarnings = FALSE)

# ===================== INPUT CONTRACT ==========================
coref   <- file.path(PROC, "step3_core.tsv")                     # 必需
nmrf    <- file.path(PROC, "nmr_after_qc_final.rds")             # 必需
dietPCf <- file.path(PROC, "diet_pca_scores.tsv")                # 可选
resf    <- file.path(RES5, "all_associations.csv")               # 可选（Step5结果）
pf_sum  <- file.path(INT,  "preflight_nobs_summary.csv")         # 可选（预检汇总）
pf_nm   <- file.path(INT,  "preflight_nobs_by_model_per_metabolite.csv") # 可选（预检逐指标）

stopifnot(file.exists(coref), file.exists(nmrf))

# ===================== LOAD CORE DATA ==========================
core <- fread(coref, sep = "\t", showProgress = FALSE)
if (!"eid" %in% names(core)) stop("step3_core.tsv 缺少列 'eid'。")
core[, eid := as.character(eid)]

# 只取 NMR 的 eid，尽快释放内存
nmr_dt <- readRDS(nmrf); setDT(nmr_dt)
if (!"eid" %in% names(nmr_dt)) stop("nmr_after_qc_final.rds 缺少列 'eid'。")
nmr_eids <- as.character(nmr_dt$eid)
rm(nmr_dt); gc()

# ===================== OPTIONAL INPUTS =========================
kPC <- 0L; PCS <- character(0); pcs <- NULL
if (file.exists(dietPCf)) {
  pcs <- fread(dietPCf, sep = "\t", showProgress = FALSE)
  if (!"eid" %in% names(pcs)) stop("diet_pca_scores.tsv 缺少列 'eid'。")
  pcs[, eid := as.character(eid)]
  PCS <- grep("^diet_PC\\d+$", names(pcs), value = TRUE)
  kPC <- length(PCS)
}

res_dt   <- if (file.exists(resf))   fread(resf)   else NULL
pf_sum_dt<- if (file.exists(pf_sum)) fread(pf_sum) else NULL
pf_nm_dt <- if (file.exists(pf_nm))  fread(pf_nm)  else NULL
if (!is.null(res_dt)) setDT(res_dt)

# ===================== HELPERS ================================
nn_fin  <- function(x) sum(is.finite(as.numeric(x)))
nn_nona <- function(x) sum(!is.na(x))
pct_non <- function(x) round(100 * mean(!is.na(x)), 2)
zsc <- function(x){
  x <- as.numeric(x); m <- mean(x, na.rm=TRUE); s <- sd(x, na.rm=TRUE)
  if (!is.finite(s) || s==0) return(rep(NA_real_, length(x)))
  (x - m) / s
}

# ===================== DERIVED VARS (Step5口径) ===============
DT0 <- copy(core)
if ("pa_total_METmin" %in% names(DT0)) DT0[, pa_total_METmin_z := zsc(log1p(pa_total_METmin))]
for (v in c("tv_h","pc_h","drive_h")) if (v %in% names(DT0)) DT0[, (paste0(v,"_z")) := zsc(get(v))]
if (kPC > 0L) DT0 <- merge(DT0, pcs[, c("eid", PCS), with = FALSE], by = "eid", all.x = TRUE)

# ===================== STAGE COUNTS ===========================
qc_txt <- file.path(INT, "diagnostics", "qc_final", "qc_report_final.txt")
UKB_total <- NA_integer_
if (file.exists(qc_txt)) {
  ln <- readLines(qc_txt, warn=FALSE, encoding="UTF-8")
  hit <- ln[grepl("原始样本|Raw\\s+samples", ln, ignore.case=TRUE)]
  if (length(hit)) {
    num <- gsub("[^0-9]", "", hit[1]); if (nchar(num)) UKB_total <- as.integer(num)
  }
}
NMR_qc_n   <- length(nmr_eids)
n_webq_ge1 <- sum(DT0$n_webq_valid >= 1, na.rm = TRUE)
n_webq_ge2 <- sum(DT0$n_webq_valid >= 2, na.rm = TRUE)

AN <- DT0[n_webq_valid >= 2]
AN <- AN[eid %in% nmr_eids]               # 交集
if (!"eid" %in% names(AN)) stop("内部错误：AN 缺少 'eid' 列。")

# ===================== 核心变量非缺失（在交集上） ============
key_vars <- c("fibre_resid_z","fibre_per_1000kcal","fibre_g","energy_kcal",
              "age","sex","bmi","smoking","alcohol_freq","diabetes",
              "ethnicity","education","income","deprivation",
              "pa_total_METmin","pa_total_METmin_z","tv_h","tv_h_z","pc_h","pc_h_z","drive_h","drive_h_z",
              PCS)
kv <- intersect(key_vars, names(AN))
variable_nonmissing <- data.table(
  var = kv,
  nn  = vapply(AN[, ..kv], function(x) if (is.numeric(x)) nn_fin(x) else nn_nona(x), numeric(1)),
  pct = vapply(AN[, ..kv], pct_non, numeric(1))
)
setorder(variable_nonmissing, -pct, var)
fwrite(variable_nonmissing, file.path(DIAG, "variable_nonmissing_on_intersection.csv"))

# ===================== M1–M4（与 Step5 对齐） =================
BASE <- c("age","sex","bmi","smoking","alcohol_freq","diabetes")
PAZ  <- c("pa_total_METmin_z","tv_h_z","pc_h_z","drive_h_z")
SES  <- c("ethnicity","education","income","deprivation")
PCSv <- PCS

MODELS <- list(
  M1 = BASE,
  M2 = unique(c(BASE, PCSv)),
  M3 = unique(c(BASE, PCSv, SES)),
  M4 = unique(c(BASE, PCSv, SES, PAZ))
)

# ===================== 完全个案上限（不含Y缺失） ==============
EXPO_LIST <- list(
  fibre_resid_z      = FALSE,  # add_energy = FALSE
  fibre_per_1000kcal = TRUE,   # add_energy = TRUE
  fibre_g            = TRUE    # add_energy = TRUE
)
upper_list <- list()
for (mn in names(MODELS)) {
  covs <- MODELS[[mn]]
  for (ex in names(EXPO_LIST)) {
    add_energy <- isTRUE(EXPO_LIST[[ex]])
    need <- intersect(c("eid", ex, covs, if (add_energy) "energy_kcal"), names(AN))
    n_up <- if (length(need)) sum(complete.cases(AN[, ..need])) else NA_integer_
    upper_list[[length(upper_list)+1L]] <- data.table(model=mn, exposure=ex, n_upper=n_up)
  }
}
upper_bounds <- rbindlist(upper_list, use.names=TRUE)
fwrite(upper_bounds, file.path(DIAG, "complete_case_upper_bounds_from_trace.csv"))
upper_main <- upper_bounds[exposure == "fibre_resid_z"]

# ===================== 实际 nobs（若有 Step5 结果） ============
nobs_realized <- NULL; per_metabolite_n <- NULL
if (!is.null(res_dt) && all(c("model","n") %in% names(res_dt))) {
  nobs_realized <- res_dt[, .(
    n_min = min(n, na.rm=TRUE),
    n_q25 = as.integer(quantile(n, .25, na.rm=TRUE)),
    n_med = as.integer(quantile(n, .50, na.rm=TRUE)),
    n_q75 = as.integer(quantile(n, .75, na.rm=TRUE)),
    n_max = max(n, na.rm=TRUE),
    n_na  = sum(is.na(n))
  ), by=.(model)]
  fwrite(nobs_realized, file.path(DIAG, "model_nobs_realized_from_res.csv"))
  if (!"metabolite" %in% names(res_dt) && "outcome" %in% names(res_dt)) {
    res_dt[, metabolite := sub("__tx$", "", outcome)]
  }
  if ("metabolite" %in% names(res_dt)) {
    per_metabolite_n <- res_dt[, .(
      n_min = min(n, na.rm=TRUE),
      n_med = as.integer(quantile(n, .50, na.rm=TRUE)),
      n_max = max(n, na.rm=TRUE)
    ), by=.(model, metabolite)]
    per_metabolite_n <- merge(per_metabolite_n, upper_main[, .(model, n_upper)], by="model", all.x=TRUE)
    per_metabolite_n[, drop_vs_upper := n_upper - n_med]
    fwrite(per_metabolite_n, file.path(DIAG, "per_metabolite_n_vs_upper_bound.csv"))
  }
}

# ===================== Sankey/CONSORT 数据 =====================
stages <- rbindlist(list(
  data.table(stage_id="S0", label="UKB 总体",            n=UKB_total),
  data.table(stage_id="S1", label="NMR（QC后）",         n=NMR_qc_n),
  data.table(stage_id="S2", label="WebQ ≥1 天",          n=n_webq_ge1),
  data.table(stage_id="S3", label="WebQ ≥2 天",          n=n_webq_ge2),
  data.table(stage_id="S4", label="交集（WebQ≥2 ∩ NMR）", n=nrow(AN))
), fill = TRUE)
fwrite(stages, file.path(DIAG, "stages_summary.csv"))

edges <- rbindlist(list(
  data.table(from="S0", to="S1"),
  data.table(from="S0", to="S2"),
  data.table(from="S2", to="S3"),
  data.table(from="S3", to="S4"),
  data.table(from="S1", to="S4")
))
fwrite(edges, file.path(DIAG, "population_flow_edges.csv"))

# ===================== 人类可读报告（文本） ====================
repf <- file.path(DIAG, "study_population_audit.txt")
con  <- file(repf, open="wt", encoding="UTF-8")

# —— 修复点：使用 on.exit 做幂等清理，避免重复 close 报错 —— #
sink(con, split = TRUE)
on.exit({
  while (sink.number() > 0) sink()
  if (isOpen(con)) close(con)
}, add = TRUE)

cat("UKB Fibre–PA–NMR 研究对象审计报告\n")
cat("=================================\n\n")
cat(sprintf("运行时间：%s\n工程根目录：%s\n\n", as.character(Sys.time()), ROOT))
cat("[总体与关键里程碑]\n")
cat(sprintf("UKB 总体（参考）      : %s\n", ifelse(is.na(UKB_total), "NA（未从 QC 文本解析到）", format(UKB_total, big.mark=","))))
cat(sprintf("NMR（QC后，标准版）   : %s\n", format(NMR_qc_n, big.mark=",")))
cat(sprintf("WebQ ≥1 天            : %s\n", format(n_webq_ge1, big.mark=",")))
cat(sprintf("WebQ ≥2 天（主分析）  : %s\n", format(n_webq_ge2, big.mark=",")))
cat(sprintf("交集（WebQ≥2 ∩ NMR）  : %s\n\n", format(nrow(AN), big.mark=",")))
if (kPC > 0L) {
  pc_full <- sum(complete.cases(AN[, ..PCS]))
  cat(sprintf("饮食PC（K=%d；交集上完整非缺失）: %s\n\n", kPC, format(pc_full, big.mark=",")))
}
cat("[核心变量可用性（在主分析交集上）]\n")
print(variable_nonmissing[order(-pct)][, .(var, nn, pct)])
cat("\n[模型完全个案上限（不含代谢物Y缺失；Step5口径）]\n")
print(upper_bounds[order(model, exposure)])
if (!is.null(nobs_realized)) {
  cat("\n[模型实际 nobs（合并代谢物Y缺失影响；基于 Step5 结果）]\n")
  print(nobs_realized[order(model)])
}
if (!is.null(per_metabolite_n)) {
  cat("\n[（模型×代谢物）n 的中位数 vs. 主暴露上限]\n")
  cat("详见：per_metabolite_n_vs_upper_bound.csv\n")
}
cat("\n[文件产出位置]\n")
cat(sprintf("  %s\n", file.path(DIAG, "stages_summary.csv")))
cat(sprintf("  %s\n", file.path(DIAG, "population_flow_edges.csv")))
cat(sprintf("  %s\n", file.path(DIAG, "variable_nonmissing_on_intersection.csv")))
cat(sprintf("  %s\n", file.path(DIAG, "complete_case_upper_bounds_from_trace.csv")))
if (!is.null(nobs_realized)) cat(sprintf("  %s\n", file.path(DIAG, "model_nobs_realized_from_res.csv")))
if (!is.null(per_metabolite_n)) cat(sprintf("  %s\n", file.path(DIAG, "per_metabolite_n_vs_upper_bound.csv")))
cat("\n—— 说明 ——\n")
cat("* 阶段人数 S0–S4 便于生成 Sankey/CONSORT；M1–M4 完全个案上限与 Step5 模型口径一致；\n")
cat("* 若提供 Step5 结果，本审计同时统计“实际 nobs”分布，便于对比上限与实际下降（主要来自 Y 缺失/LOQ）。\n")
cat("* 所有统计均在“主分析交集（WebQ≥2 ∩ NMR）”上进行，以保证与主线分析口径一致。\n")

# —— on.exit 块会负责关闭 sink & 连接 —— #
cat("审计报告写入：", repf, "\n", sep = "")
# END 

##### <<< END Study Population Audit.R <<< #####


##### >>> BEGIN Step6.R >>> #####

#!/usr/bin/env Rscript
#
# Script to generate tables for Aim 2a (linear models)
#
#

rm(list = ls())

# Libraries
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(ggrepel))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(RColorBrewer))
suppressPackageStartupMessages(library(glue))
suppressPackageStartupMessages(library(pheatmap))
suppressPackageStartupMessages(library(patchwork)) # for p1 / p2

# --- Paths ---
# NOTE: Assuming script is run from project root
ROOT <- getwd()
INT  <- file.path(ROOT, "03_intermediate_data")
IND  <- file.path(ROOT, "05_results", "aim2a_linear")
OUTD <- file.path(ROOT, "05_results", "aim2a_linear", "tables_and_figures")
if (!dir.exists(OUTD)) dir.create(OUTD)
if (!dir.exists(file.path(OUTD, "tables"))) dir.create(file.path(OUTD, "tables"))
if (!dir.exists(file.path(OUTD, "figures"))) dir.create(file.path(OUTD, "figures"))
FIGD <- file.path(OUTD, "figures")
TABD <- file.path(OUTD, "tables")


# --- Globals ---

# FDR threshold
FDR_THRESH <- 0.05

# Renaming map for exposures (PA)
a2b <- c(
  "pa_acc_avg_activity" = "Overall PA",
  "pa_acc_iso_vpa" = "VPA",
  "pa_acc_iso_mpa" = "MPA",
  "pa_acc_iso_lpa" = "LPA",
  "pa_acc_iso_sed" = "Sedentary"
)
a2b_cn <- c(
  "pa_acc_avg_activity" = "总PA",
  "pa_acc_iso_vpa" = "VPA",
  "pa_acc_iso_mpa" = "MPA",
  "pa_acc_iso_lpa" = "LPA",
  "pa_acc_iso_sed" = "久坐"
)

# Renaming map for exposures (fibre)
a2b_fibre <- c(
  "fibre_g_adj" = "Total fibre (g)",
  "fibre_g_adj_x" = "Total fibre (g, unadj)",
  "fibre_g_adj_noAlc" = "Total fibre (g, no-alc)",
  "fibre_g_ea_adj" = "Total fibre (EA-adj)",
  
  "cereal_fibre_g_adj" = "Cereal fibre (g)",
  "fruit_veg_fibre_g_adj" = "Fruit & Veg fibre (g)",
  
  "cereal_fibre_g_ea_adj" = "Cereal fibre (EA-adj)",
  "fruit_veg_fibre_g_ea_adj" = "Fruit & Veg fibre (EA-adj)",
  
  "fibre_g_per1000kcal_adj" = "Total fibre (g/1000kcal)",
  "cereal_fibre_g_per1000kcal_adj" = "Cereal fibre (g/1000kcal)",
  "fruit_veg_fibre_g_per1000kcal_adj" = "Fruit & Veg fibre (g/1000kcal)"
)

a2b_fibre_cn <- c(
  "fibre_g_adj" = "总膳食纤维 (g)",
  "fibre_g_adj_x" = "总膳F (g, 未校正)",
  "fibre_g_adj_noAlc" = "总膳F (g, 不含酒精)",
  "fibre_g_ea_adj" = "总膳F (EA校正)",
  
  "cereal_fibre_g_adj" = "谷物纤维 (g)",
  "fruit_veg_fibre_g_adj" = "果蔬纤维 (g)",
  
  "cereal_fibre_g_ea_adj" = "谷物纤维 (EA校正)",
  "fruit_veg_fibre_g_ea_adj" = "果蔬纤维 (EA校正)",
  
  "fibre_g_per1000kcal_adj" = "总膳F (g/1000kcal)",
  "cereal_fibre_g_per1000kcal_adj" = "谷物纤维 (g/1000kcal)",
  "fruit_veg_fibre_g_per1000kcal_adj" = "果蔬纤维 (g/1000kcal)"
)

# Renaming map for model
m2b <- c(
  "crude" = "Model 1",
  "adj"   = "Model 2",
  "adj_pa" = "Model 3 (PA)",
  "adj_fibre" = "Model 3 (fibre)",
  "adj_both" = "Model 4"
)
m2b_cn <- c(
  "crude" = "模型 1",
  "adj"   = "模型 2",
  "adj_pa" = "模型 3 (PA)",
  "adj_fibre" = "模型 3 (膳F)",
  "adj_both" = "模型 4"
)


# === (1) Load Data ===
#
# Load the annotated results file from Step5_postproc
# This file already contains the merged dictionary and FDR-corrected p-values.
#
resf_annotated <- file.path(IND, "results_postproc", "all_associations_annotated_fdr.csv")
if (!file.exists(resf_annotated)) {
  stop(paste("! FATAL: Annotated results file not found, please run Step5_postproc first.",
             "Missing file:", resf_annotated))
}
cat(sprintf("Loading annotated results from: %s\n", resf_annotated))
res <- fread(resf_annotated)


# === (2) Data Prep ===
#
# Apply consistent renaming for columns
#
setnames(res, names(a2b), a2b[names(a2b)], skip_absent = TRUE)
setnames(res, names(a2b_fibre), a2b_fibre[names(a2b_fibre)], skip_absent = TRUE)


#
# NOTE: The redundant FDR calculation is removed, as 'p_fdr_cem'
# is already present in 'all_associations_annotated_fdr.csv'.
#
# Original line removed:
# res[, p_fdr_cem := p.adjust(p.value, method = "fdr"), by = .(context, exposure, model)]
#


#
# Tag significance
#
res[, sig := "NS"]
res[p_fdr_cem < FDR_THRESH, sig := "Sig"]
res[, sig := factor(sig, levels = c("NS", "Sig"))]

# Count hits
res[, n_total := .N, by = .(context, exposure, model)]
res[, n_sig := sum(sig == "Sig"), by = .(context, exposure, model)]


# === (3) Analysis & Tables ===


## Table 5. Category enrichment (bar)
#
# Which categories are most hit?
#
cat("Generating Table 5 (Category Enrichment)...\n")
# Find the first available category column to use for grouping
# This logic is preserved from the original script.
cat_col <- intersect(
  c("class", "category", "subclass", "nmr_cat_top", "nmr_cat_detail"), 
  names(res)
)[1]
cat(sprintf("Using column '%s' for category enrichment.\n", cat_col))

if (is.na(cat_col)) {
  warning("! Skipping Table 5: No category columns found in the annotated file.")
} else {
  
  # Calculate stats per category
  t5_dat <- res[
    , 
    .(n_total = .N, 
      n_sig = sum(sig == "Sig")), 
    by = .(context, exposure, model, get(cat_col))
  ]
  setnames(t5_dat, "get", "category")
  
  # Filter out categories with 0 hits (optional, but cleaner)
  t5_dat <- t5_dat[n_total > 0]
  
  # Calculate percentages
  t5_dat[, pct_sig := (n_sig / n_total)]
  
  # Clean up NaNs (from categories with 0 total)
  t5_dat[is.na(pct_sig), pct_sig := 0]
  
  # Format for output
  t5_dat[, pct_sig_str := paste0(sprintf("%.1f", pct_sig * 100), "%")]
  t5_dat[, n_str := paste0(n_sig, "/", n_total)]
  
  # Order by percentage
  setorder(t5_dat, context, exposure, model, -pct_sig)
  
  # --- Save Table 5 ---
  # Save the raw data table
  fn_t5 <- file.path(TABD, "Table5_category_enrichment_summary.csv")
  fwrite(t5_dat, fn_t5)
  cat(sprintf("Saved Table 5 data to %s\n", fn_t5))
  
  # Optional: Save a "wide" version for easier reading
  t5_wide <- dcast(
    t5_dat, 
    category + context + model ~ exposure, 
    value.var = "n_str"
  )
  fn_t5w <- file.path(TABD, "Table5_category_enrichment_summary_WIDE.csv")
  fwrite(t5_wide, fn_t5w)
  
}


# ... (Other tables/analyses from the original script would go here) ...


cat("Step 6 finished.\n") 

##### <<< END Step6.R <<< #####


##### >>> BEGIN Step7.R >>> #####

#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table); library(glue); library(ggplot2); library(stringr)
})

# ============ CONFIG ============
FDR_CUTOFF   <- 0.05
TOP_N_LABEL  <- 15
THEME_BASE   <- theme_bw(base_size = 11)

# --- NMR 注释与标签优先级设置 ---
# 默认使用 short_code；当代谢物命中白名单时，优先使用 label_short
# 白名单可填：数值 field_id（如 23455）、"p23455"、或 "p23455_i0"
LABEL_SHORT_WHITELIST <- c()   # 例：c("p23455","23455","p23453_i0")

# 注释文件候选（自动就近取第一个存在的）
ANNOT_CANDIDATES <- c(
  file.path(getwd(), "05_results", "aim2a_linear", "results_postproc",
            "all_associations_annotated_fdr.csv"),
  # 你项目本机路径（按你的要求保留绝对路径作为备选）
  "/Users/seanmacmini/Documents/UKB_Fiber_PA_Study/05_results/aim2a_linear/results_postproc/all_associations_annotated_fdr.csv"
)

# 仅输出 PNG（避免 PDF & 字符集警告）
save_png <- function(filename, plot, width = 7, height = 5, dpi = 300) {
  ggplot2::ggsave(filename = filename, plot = plot,
                  width = width, height = height, dpi = dpi, units = "in")
}

# ============ PATHS ============
ROOT <- getwd()
PROC <- file.path(ROOT, "04_processed_data")
INT  <- file.path(ROOT, "03_intermediate_data")
RES5 <- file.path(ROOT, "05_results", "aim2a_linear")

OUT_ROOT   <- file.path(ROOT, "05_results")
OUT_TABLES <- file.path(OUT_ROOT, "Tables")
OUT_FIG    <- file.path(OUT_ROOT, "Figures")
OUT_COMB   <- file.path(OUT_FIG,  "_Combined")
dir.create(OUT_TABLES, recursive=TRUE, showWarnings=FALSE)
dir.create(OUT_FIG,    recursive=TRUE, showWarnings=FALSE)
dir.create(OUT_COMB,   recursive=TRUE, showWarnings=FALSE)

# 主要输入（保留对 core 的存在性检查）
coref  <- file.path(PROC, "step3_core.tsv")
assocf <- file.path(RES5, "all_associations.csv")
stopifnot(file.exists(coref), file.exists(assocf))

# ============ Fig1：Sankey 边表兜底生成，确保含 'value' ============
DIAG    <- file.path(RES5, "diagnostics", "study_population_audit")
stagesf <- file.path(DIAG, "stages_summary.csv")
ubf     <- file.path(DIAG, "complete_case_upper_bounds_from_trace.csv")  # 主用
nrf     <- file.path(DIAG, "model_nobs_realized_from_res.csv")           # 回退

## >>> Fig1 edges: FIXED version（开始） <<<
build_edges_safe <- function(){
  if (!file.exists(stagesf)) { message("[Fig1] stages_summary.csv not found; skip edges."); return(invisible(NULL)) }
  ST <- data.table::fread(stagesf, showProgress = FALSE)
  data.table::setDT(ST); data.table::setnames(ST, tolower(names(ST)))
  # 统一 stage_id 为大写，避免 "s4" / "S4" 不匹配
  if ("stage_id" %in% names(ST)) ST[, stage_id := toupper(as.character(stage_id))]
  n_S4 <- ST[stage_id == "S4", as.integer(n)][1L]
  
  # 每个模型聚合为一行的工具函数
  agg_edges <- function(DT, val_col, fun){
    data.table::setDT(DT); data.table::setnames(DT, tolower(names(DT)))
    if (!all(c("model", val_col) %in% names(DT))) return(NULL)
    out <- DT[, .(value = fun(get(val_col), na.rm = TRUE)),
              by = .(to = toupper(as.character(model)))]
    out[, `:=`(from = "S4", value = as.integer(round(value)))]
    unique(out[is.finite(value)], by = c("from","to"))
  }
  
  edges_M <- NULL
  if (file.exists(ubf)) {
    UB <- data.table::fread(ubf, showProgress = FALSE)
    # 上限：取 max(n_upper)
    edges_M <- agg_edges(UB, "n_upper", max)
  }
  if (is.null(edges_M) || !nrow(edges_M)) {
    if (file.exists(nrf)) {
      NR <- data.table::fread(nrf, showProgress = FALSE)
      # 回退：取 median(n_med)
      edges_M <- agg_edges(NR, "n_med", median)
    }
  }
  if (is.null(edges_M) || !nrow(edges_M)) { message("[Fig1] no UB/NR; skip edges."); return(invisible(NULL)) }
  
  # 若 S4 的 n 缺失，回退为下游边的最大值（更保守）
  if (!is.finite(n_S4)) n_S4 <- max(edges_M$value, na.rm = TRUE)
  
  EDGES <- data.table::rbindlist(list(
    data.table::data.table(from = "S0", to = "S4", value = as.integer(n_S4)),
    edges_M[order(to)]
  ), use.names = TRUE, fill = TRUE)
  
  # 质量约束：非负，且不超过 S4 的 n
  EDGES[value < 0L, value := 0L]
  EDGES[to != "S4" & value > n_S4, value := n_S4]
  
  data.table::fwrite(EDGES, file.path(DIAG, "population_flow_edges.csv"))
  message("[Fig1] edges written with 'value' (dedup & aggregated).")
}
build_edges_safe()
## >>> Fig1 edges: FIXED version（结束） <<<

# ============ LOAD ============
core <- fread(coref, sep="\t", showProgress=FALSE)
if (!"eid" %in% names(core)) stop("step3_core.tsv 缺少 'eid'")
core[, eid := as.character(eid)]

res <- fread(assocf); setDT(res)

# ---- 统一 outcome → metabolite 键
strip_tx <- function(v) sub("__tx$","", v)
res[, metabolite := strip_tx(outcome)]

# ---- fiber/fibre 命名统一（保障分面一致）
map_expo <- c("fiber_g"="fibre_g",
              "fiber_per_1000kcal"="fibre_per_1000kcal",
              "fiber_resid_z"="fibre_resid_z")
if ("exposure" %in% names(res))
  res[, exposure := ifelse(exposure %in% names(map_expo),
                           unname(map_expo[exposure]), exposure)]

# ---- 归一化 context
norm_one <- function(x){
  if (is.null(x) || is.na(x) || x == "") return("main")
  s <- tolower(trimws(as.character(x)))
  if (grepl("main|primary", s)) return("main")
  if (grepl("int", s) && grepl("sb|sedent|tv|pc|drive", s)) return("int_sb")
  if (grepl("int", s) && grepl("pa|met", s)) return("int_pa")
  if (grepl("^expo_x_.*sb", s)) return("int_sb")
  if (grepl("^expo_x_.*pa", s)) return("int_pa")
  return("main")
}
res[, context_norm := vapply(context, norm_one, character(1))]

# ============ 注释：读取 short_code / label_short（可选，不阻塞主流程） ============
canon_met_id <- function(x){
  v <- as.character(x); v <- trimws(v)
  out <- character(length(v))
  for (i in seq_along(v)) {
    s <- v[i]
    if (is.na(s) || s=="") { out[i] <- NA_character_; next }
    if (grepl("^[0-9]+$", s))           out[i] <- sprintf("p%s_i0", s)
    else if (grepl("^p[0-9]+$", s))     out[i] <- paste0(tolower(s), "_i0")
    else if (grepl("^p[0-9]+_i[0-9]+$", s)) out[i] <- tolower(s)
    else out[i] <- tolower(s)
  }
  out
}

annf <- NA_character_
for (cand in ANNOT_CANDIDATES) if (file.exists(cand)) { annf <- cand; break }
ann <- NULL
if (!is.na(annf)) {
  ann <- fread(annf, showProgress=FALSE)
  setDT(ann); setnames(ann, tolower(names(ann)))
  # 尝试构造 metabolite 键
  if (!"metabolite" %in% names(ann)) {
    if ("outcome" %in% names(ann)) ann[, metabolite := strip_tx(outcome)]
    if (!"metabolite" %in% names(ann) && "example_var" %in% names(ann))
      ann[, metabolite := canon_met_id(example_var)]
    if (!"metabolite" %in% names(ann) && "field_id_num" %in% names(ann))
      ann[, metabolite := canon_met_id(field_id_num)]
  }
  
  # 合并注释列：短名/类别/名称/单位
  res <- merge(
    res,
    unique(ann[, .SD, .SDcols = intersect(
      c("metabolite","short_code","label_short",
        "nmr_cat_top","nmr_cat_detail","nmr_name_en","nmr_name_cn","unit_final"),
      names(ann)
    )]),
    by = "metabolite", all.x = TRUE
  )
  
  # 若注释里有 p_fdr_cem，尽量用四键对齐；退回到 outcome 或 metabolite 级
  if ("p_fdr_cem" %in% names(ann)) {
    if (all(c("metabolite","exposure","model","context") %in% names(ann))) {
      res <- merge(res,
                   unique(ann[, .(metabolite,exposure,model,context,p_fdr_cem)]),
                   by = c("metabolite","exposure","model","context"), all.x = TRUE)
    } else if (all(c("outcome","exposure","model","context") %in% names(ann))) {
      res <- merge(res,
                   unique(ann[, .(outcome,exposure,model,context,p_fdr_cem)]),
                   by = c("outcome","exposure","model","context"), all.x = TRUE)
    } else {
      res <- merge(res,
                   unique(ann[, .(metabolite,p_fdr_cem)]),
                   by = "metabolite", all.x = TRUE)
    }
  }
  
  # 标签优先级：短名白名单用 label_short，否则用 short_code
  whitelist <- canon_met_id(LABEL_SHORT_WHITELIST)
  res[, label_default := fifelse(!is.na(short_code) & short_code != "", short_code,
                                 fifelse(!is.na(label_short) & label_short != "", label_short, metabolite))]
  res[, label_plot := fifelse(metabolite %in% whitelist &
                                !is.na(label_short) & label_short != "", label_short, label_default)]
}
# === 注释可选：若未读到注释，兜底标签为 metabolite ===
if (!"label_plot" %in% names(res)) res[, label_plot := metabolite]

# ---- 统一 p 值优先级（优先 p_fdr_cem；否则 p_fdr；否则 p.value）
has_fdr <- "p_fdr" %in% names(res)
fallback <- if (has_fdr) res$p_fdr else res$p.value
if ("p_fdr_cem" %in% names(res)) {
  res[, p_use := fifelse(is.finite(p_fdr_cem), p_fdr_cem, fallback)]
} else {
  res[, p_use := fallback]
}
# 极小 p 保护（避免 -log10(0)=Inf）
res[, p_plot := pmax(p_use, 1e-300, na.rm = TRUE)]
res[, neglog10p := -log10(p_plot)]
res[, abs_beta := abs(beta)]
res[, sig := is.finite(p_use) & p_use < FDR_CUTOFF]

# 友好名与 key
nice_expo <- function(x) {
  switch(x,
         "fibre_g"            = "Fibre (g/day)",
         "fibre_resid_z"      = "Fibre (residual, Z)",
         "fibre_per_1000kcal" = "Fibre per 1000 kcal",
         x)
}
key_expo <- function(x) {
  switch(x,
         "fibre_g"            = "Fibre_g_day",
         "fibre_resid_z"      = "Fibre_residual_Z",
         "fibre_per_1000kcal" = "Fibre_per_1000_kcal",
         gsub("[^A-Za-z0-9]+","_",x))
}

# ============ Volcano 画图函数 ============
make_volcano <- function(DT, m, e, ctx="main") {
  sub <- DT[model == m & exposure == e & context_norm == ctx & is.finite(p_use)]
  if (nrow(sub) == 0L) { message(glue("Skip: no rows for {m}, {e}, {ctx}")); return(invisible(NULL)) }
  sub <- sub[order(-abs(beta), p_use)]  # 稳妥排序
  
  key <- glue("{m}_{key_expo(e)}_{ctx}")
  p <- ggplot(sub, aes(x = beta, y = -log10(p_plot))) +
    geom_point(aes(color = p_use < FDR_CUTOFF), size = 1.2, alpha = 0.8) +
    scale_color_manual(values = c("FALSE" = "grey60", "TRUE" = "red3"),
                       name = glue("FDR<{FDR_CUTOFF}")) +
    THEME_BASE +
    labs(title = glue("Volcano - {m}, {nice_expo(e)}, {str_to_title(ctx)}"),
         x = "Effect size (beta)", y = "-log10(p)") +
    theme(legend.position = "top", plot.title = element_text(hjust = 0.5))
  
  # 稳健的 Top-N 标签（beta / p 坐标都必须有限）
  lab_df <- sub[p_plot > 0 & is.finite(p_plot) & is.finite(beta) & p_use < FDR_CUTOFF][
    !is.na(label_plot) & label_plot != "" ][order(-abs(beta))][1:min(TOP_N_LABEL, .N)]
  if (nrow(lab_df)) {
    p <- p + geom_text(data = lab_df, aes(label = label_plot),
                       size = 2.8, vjust = -0.3, check_overlap = TRUE, na.rm = TRUE)
  }
  
  # 保存
  save_png(file.path(OUT_FIG, glue("Fig_Volcano_{key}.png")), p)
  fwrite(sub, file.path(OUT_TABLES, glue("Fig_Volcano_{key}_data.csv")))
}

# ============ 批量出图 ============
MODELS   <- intersect(c("M1","M2","M3","M4"), unique(res$model))
EXPOSURE <- intersect(c("fibre_g","fibre_resid_z","fibre_per_1000kcal"), unique(res$exposure))

for (m in MODELS) for (e in EXPOSURE) make_volcano(res, m, e, "main")
if (any(res$context_norm=="int_pa"))
  for (m in MODELS) for (e in EXPOSURE) make_volcano(res, m, e, "int_pa")
if (any(res$context_norm=="int_sb"))
  for (m in MODELS) for (e in EXPOSURE) make_volcano(res, m, e, "int_sb")

# ============ Heatmap 数据（可外部绘制） ============
res_main <- res[context_norm=="main" & is.finite(p_use)]
if (nrow(res_main)) {
  top <- res_main[order(-abs_beta)][1:min(50L, .N)]
  top[, col := paste(model, exposure, sep="|")]
  wide <- dcast(top, metabolite ~ col, value.var="beta")
  fwrite(top,  file.path(OUT_TABLES, "Fig_Heatmap_Main_TopMetabolites_data.csv"))
}

# ============ 显著结果总表（辅助审稿） ============
sig_all <- res[is.finite(p_use) & p_use < FDR_CUTOFF]
if (nrow(sig_all)) {
  setorder(sig_all, model, exposure, context_norm, -abs_beta)
  fwrite(sig_all, file.path(OUT_TABLES, "TableS_Significant_Findings.csv"))
}
## >>> Category signature（Main + M2；每代谢物仅计一次 & 双口径输出）（开始） <<<
# A：显著口径（q<0.05）输出到 *_sig.csv/png
# B：总体趋势（不过滤 q）输出到原始 *_MainM2.csv/png（保持你当前文件名，避免影响下游）

if ("nmr_cat_top" %in% names(res)) {
  m_use <- if ("M2" %in% MODELS) "M2" else MODELS[1]
  
  # 1) 仅保留 Main + m_use + 有类别 + p_use 有效
  sub0 <- res[context_norm=="main" & model==m_use &
                is.finite(p_use) & !is.na(nmr_cat_top)]
  if (nrow(sub0)) {
    # 2) 每代谢物选代表行：优先 residual-Z，其次 p_use 最小（先建优先级列再排序）
    sub0[, exposure := tolower(as.character(exposure))]
    sub0[, exposure := sub("^fiber", "fibre", exposure)]
    sub0[, expo_priority := as.integer(exposure != "fibre_resid_z")]
    data.table::setorder(sub0, metabolite, expo_priority, p_use)
    rep1 <- sub0[, .SD[1L], by = metabolite]  # 每代谢物仅保留一行
    n_metab <- data.table::uniqueN(rep1$metabolite)
    
    # ---------- B) 总体趋势（不过滤 q） ----------
    sum_all <- rep1[, .(pos = sum(beta > 0),
                        neg = sum(beta < 0)),
                    by = .(nmr_cat_top)]
    sum_all[, net := pos - neg]
    data.table::setorder(sum_all, -net)
    
    data.table::fwrite(sum_all, file.path(OUT_TABLES, "Fig_CategorySignature_MainM2.csv"))
    p_all <- ggplot2::ggplot(sum_all,
                             ggplot2::aes(x = reorder(nmr_cat_top, net), y = net)) +
      ggplot2::geom_col() +
      ggplot2::coord_flip() + THEME_BASE +
      ggplot2::labs(x = "NMR top category",
                    y = "Signed count (pos - neg)",
                    title = "Category signature (Main, M2, all)") +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
    save_png(file.path(OUT_FIG, "Fig_CategorySignature_MainM2.png"),
             p_all, width = 6, height = 6, dpi = 300)
    
    # 轻量 QA（不阻断）：总(正+负)不应超过代谢物数
    tot_all <- sum(sum_all$pos + sum_all$neg, na.rm = TRUE)
    if (is.finite(tot_all) && tot_all > n_metab) {
      warning(glue::glue("[CategorySignature-all] total={tot_all} > unique metabolites={n_metab}; check dedup."))
    } else {
      message(glue::glue("[CategorySignature-all] OK: total={tot_all} <= unique metabolites={n_metab}."))
    }
    
    # ---------- A) 显著口径（q<0.05） ----------
    rep_sig <- rep1[p_use < FDR_CUTOFF]
    if (nrow(rep_sig)) {
      sum_sig <- rep_sig[, .(pos = sum(beta > 0),
                             neg = sum(beta < 0)),
                         by = .(nmr_cat_top)]
      sum_sig[, net := pos - neg]
      data.table::setorder(sum_sig, -net)
      
      data.table::fwrite(sum_sig, file.path(OUT_TABLES, "Fig_CategorySignature_MainM2_sig.csv"))
      p_sig <- ggplot2::ggplot(sum_sig,
                               ggplot2::aes(x = reorder(nmr_cat_top, net), y = net)) +
        ggplot2::geom_col() +
        ggplot2::coord_flip() + THEME_BASE +
        ggplot2::labs(x = "NMR top category",
                      y = "Signed count (pos - neg)",
                      title = glue::glue("Category signature (Main, {m_use}, q<{FDR_CUTOFF})")) +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
      save_png(file.path(OUT_FIG, "Fig_CategorySignature_MainM2_sig.png"),
               p_sig, width = 6, height = 6, dpi = 300)
      
      tot_sig <- sum(sum_sig$pos + sum_sig$neg, na.rm = TRUE)
      if (is.finite(tot_sig) && tot_sig > n_metab) {
        warning(glue::glue("[CategorySignature-sig] total={tot_sig} > unique metabolites={n_metab}; check dedup."))
      } else {
        message(glue::glue("[CategorySignature-sig] OK: total={tot_sig} <= unique metabolites={n_metab}."))
      }
    } else {
      message("[CategorySignature-sig] No significant metabolites (q below cutoff).")
    }
    
  } else {
    message("[CategorySignature] No rows for Main/M2 with finite p and category.")
  }
} else {
  message("[CategorySignature] 'nmr_cat_top' not found in res; skip.")
}
## >>> Category signature（Main + M2；每代谢物仅计一次 & 双口径输出）（结束） <<<

# ============ Fig2/Fig3：跨暴露一致性 + β/SE/CI/β_std ============
# ---- 1) 跨暴露一致性表（main + M2 为主；若无 M2 则取 MODELS[1]）
m_use <- if ("M2" %in% MODELS) "M2" else MODELS[1]

# 基础长表（保留原有一致性判定）
xx <- res[context_norm=="main" & model==m_use,
          .(metabolite, exposure, beta, p_use)]
xx[, sign := fifelse(p_use < FDR_CUTOFF, fifelse(beta>0, "+", "-"), "0")]

# 方向/显著性的编码宽表
wide_sign <- dcast(xx, metabolite ~ exposure, value.var="sign")

# 行内最小 q（对 p_use 取 min 即可；p_use 已优先 p_fdr_cem）
xx_minq <- res[context_norm=="main" & model==m_use,
               .(q_min = min(p_use, na.rm=TRUE)), by=metabolite]

# 合并得到一致性判定（原逻辑保持不变）
consis <- merge(wide_sign, xx_minq, by="metabolite", all.x=TRUE)
exp_cols <- intersect(c("fibre_g","fibre_resid_z","fibre_per_1000kcal"), names(consis))
if (length(exp_cols) == 0L) {
  consis[, consistent := FALSE]
} else {
  M <- as.matrix(consis[, ..exp_cols]); M[is.na(M)] <- "0"
  n_sig    <- rowSums(M == "+" | M == "-", na.rm=TRUE)
  same_dir <- ((rowSums(M == "+", na.rm=TRUE) > 0) + (rowSums(M == "-", na.rm=TRUE) > 0)) == 1
  consis[, `:=`(consistent = (n_sig >= 2 & same_dir))]
}

# >>> 合并 β.*（供 Fig3 β–β 散点用） <<<
wide_beta <- dcast(xx[, .(metabolite, exposure, beta)], metabolite ~ exposure, value.var = "beta")
if (nrow(wide_beta)) {
  new_names <- setdiff(names(wide_beta), "metabolite")
  data.table::setnames(wide_beta, new_names, paste0("beta.", new_names))
  consis <- merge(consis, wide_beta, by="metabolite", all.x=TRUE)
}

## >>> 可选优化1：附加 SE 与 95%CI（开始） <<<
# 选择 SE 列名（兼容 std.error / se）
se_col <- intersect(c("se","std.error"), names(res))
if (length(se_col)) {
  se_col <- se_col[1L]
  xx_ci <- res[context_norm=="main" & model==m_use,
               .(metabolite, exposure, beta, se = get(se_col))]
  xx_ci[, `:=`(lci95 = beta - 1.96 * se,
               uci95 = beta + 1.96 * se)]
  # 转宽：se.*
  wide_se <- dcast(xx_ci[, .(metabolite, exposure, se)],
                   metabolite ~ exposure, value.var="se")
  if (nrow(wide_se)) {
    newn <- setdiff(names(wide_se), "metabolite")
    data.table::setnames(wide_se, newn, paste0("se.", newn))
    consis <- merge(consis, wide_se, by="metabolite", all.x=TRUE)
  }
  # 转宽：lci95.* / uci95.*
  wide_lci <- dcast(xx_ci[, .(metabolite, exposure, lci95)],
                    metabolite ~ exposure, value.var="lci95")
  wide_uci <- dcast(xx_ci[, .(metabolite, exposure, uci95)],
                    metabolite ~ exposure, value.var="uci95")
  if (nrow(wide_lci)) {
    newn <- setdiff(names(wide_lci), "metabolite")
    data.table::setnames(wide_lci, newn, paste0("lci95.", newn))
    consis <- merge(consis, wide_lci, by="metabolite", all.x=TRUE)
  }
  if (nrow(wide_uci)) {
    newn <- setdiff(names(wide_uci), "metabolite")
    data.table::setnames(wide_uci, newn, paste0("uci95.", newn))
    consis <- merge(consis, wide_uci, by="metabolite", all.x=TRUE)
  }
} else {
  message("[Opt1] SE column not found in all_associations; skip se/CI augmentation.")
}
## >>> 可选优化1：附加 SE 与 95%CI（结束） <<<

## >>> 可选优化2：附加 标准化β（每 1 SD 暴露；开始） <<<
# 优先读 Step5_postproc 的 Exposure_SD.csv，其次 Tables，再退 INT
EXPO_SD_CANDIDATES <- c(
  file.path(RES5, "results_postproc", "Exposure_SD.csv"),
  file.path(OUT_TABLES, "Exposure_SD.csv"),
  file.path(RES5, "results_postproc", "exposure_sd.csv"),
  file.path(OUT_TABLES, "exposure_sd.csv"),
  file.path(INT,  "exposure_sd_summary.csv")
)

read_expo_sd <- function() {
  for (f in EXPO_SD_CANDIDATES) {
    if (file.exists(f)) {
      SD <- tryCatch(data.table::fread(f, showProgress = FALSE),
                     error = function(e) NULL)
      if (is.null(SD)) next
      data.table::setDT(SD); data.table::setnames(SD, tolower(names(SD)))
      if (!all(c("exposure","sd") %in% names(SD))) next
      SD[, exposure := gsub("^fiber","fibre", tolower(as.character(exposure)))]
      SD <- SD[is.finite(sd)]
      if (nrow(SD)) {
        SD <- unique(SD[, .(exposure, sd)])
        # 记录“文件法”来源（新增）
        attr(SD, "sd_source_method") <- "file"
        attr(SD, "sd_source_path")   <- f
        return(SD)
      }
    }
  }
  return(NULL)
}

# 2) 兜底：无 SD 表时，从 core 估计 fibre_g / fibre_per_1000kcal 的 SD —— 与 Step5(S4)完全一致
derive_sd_from_core <- function() {
  expo_cols <- intersect(c("fibre_g","fibre_per_1000kcal"), names(core))
  if (!length(expo_cols)) return(NULL)
  
  # >>> 关键补丁：与主分析口径对齐（S4 = WebQ≥2）
  core_use <- data.table::copy(core)
  if ("n_webq_valid" %in% names(core_use)) {
    core_use <- core_use[n_webq_valid >= 2]
  }
  # <<< 关键补丁结束
  
  tmp <- data.table::as.data.table(core_use[, ..expo_cols])
  out <- data.table::data.table(
    exposure = expo_cols,
    sd = vapply(tmp, function(x) stats::sd(x, na.rm = TRUE), numeric(1))
  )
  out <- out[is.finite(sd)]
  if (!nrow(out)) return(NULL)
  attr(out, "sd_source_method") <- "fallback_core_S4"  
  attr(out, "sd_source_path")   <- coref             
  out
  
}

SDMAP <- read_expo_sd()
if (is.null(SDMAP)) SDMAP <- derive_sd_from_core()
# 保证残差法 SD=1
if (is.null(SDMAP)) {
  SDMAP <- data.table::data.table(exposure = "fibre_resid_z", sd = 1.0)
} else {
  if ("fibre_resid_z" %in% SDMAP$exposure) SDMAP[exposure=="fibre_resid_z", sd := 1.0]
  else SDMAP <- rbind(SDMAP, data.table::data.table(exposure="fibre_resid_z", sd=1.0), use.names=TRUE)
}
# --- SD source bookkeeping (for manifest) ---  # NEW
sd_source_method <- attr(SDMAP, "sd_source_method")
sd_source_path   <- attr(SDMAP, "sd_source_path")
sd_md5 <- if (!is.null(sd_source_path) && file.exists(sd_source_path)) {
  as.character(tools::md5sum(sd_source_path))
} else NA_character_

# 3) 计算 beta_std.* 并合并
long_beta <- res[context_norm=="main" & model==m_use, .(metabolite, exposure, beta)]
long_beta <- merge(long_beta, SDMAP, by="exposure", all.x=TRUE)
long_beta[, beta_std := beta * sd]
wide_beta_std <- dcast(long_beta[is.finite(beta_std)], metabolite ~ exposure, value.var = "beta_std")
if (nrow(wide_beta_std)) {
  nms <- setdiff(names(wide_beta_std), "metabolite")
  data.table::setnames(wide_beta_std, nms, paste0("beta_std.", nms))
  consis <- merge(consis, wide_beta_std, by="metabolite", all.x=TRUE)
} else {
  message("[Opt2] No SD table and no core-derived SD; beta_std.* not added.")
}
## >>> 可选优化2：附加 标准化β（结束） <<<

# ---- 写出一致性总表（文件名不变，向后兼容）
fwrite(consis[order(q_min)], file.path(OUT_TABLES, "Table_CrossExposure_Consistency_MainM2.csv"))

# ============ Fig2：哨兵集合（森林图长表） ============
sentinel <- res[context_norm=="main" & is.finite(p_use)][order(p_use)][1:min(20L,.N), .(metabolite)]
# Forest 的 se 列名容错（std.error 或 se）
se_col_forest <- if ("std.error" %in% names(res)) "std.error" else if ("se" %in% names(res)) "se" else NA_character_
forest <- merge(sentinel, res, by="metabolite")
keep_cols <- c("metabolite","model","exposure","beta","p_use")
if (!is.na(se_col_forest)) keep_cols <- c(keep_cols, se_col_forest)
forest <- forest[, ..keep_cols]
setnames(forest, old = se_col_forest, new = "se", skip_absent = TRUE)
setorder(forest, metabolite, model, exposure)
fwrite(forest, file.path(OUT_TABLES, "Table_Forest_Sentinels.csv"))

# 仅替换 Step7(最新)V4 的 “# ============ 联系表：每页 ≤3×3制 ============” 代码块
# 其他任何位置一律不动（Volcano、manifest、SE/CI/βstd 等保持原样）

# 仅替换 Step7(最新)V4 中的 “# ============ 联系表：每页 ≤3×3制 ============” 代码块
# 目标：在 3×3 联系表的写盘处避免 “NoEncodeDelegateForThisImageFormat ''”
# 思路：不再 resize；montage 显式指定几何串；写盘前探测可写格式，优先 PNG → 否则回退 JPEG。

# 仅替换 Step7(最新)V4 中的 “# ============ 联系表：每页 ≤3×3制 ============” 代码块
# 保持其余逻辑完全不变（Volcano、manifest、SE/CI/β_std、一致性、类别签名等）
# 关键：不再 resize；montage 显式 geometry；写盘显式 format='PNG'（你的环境 PNG/JPEG/TIFF 均 OK）

# ============ 联系表：每页 ≤3×3（PNG-only，稳健几何） ============
if (requireNamespace("magick", quietly = TRUE)) {
  library(magick)
  cnt <- res[is.finite(p_use) & p_use < FDR_CUTOFF, .N, by=.(context_norm, model, exposure)]
  if (nrow(cnt)) {
    grp <- cnt[, .(n_sig_total = sum(N)), by=.(context_norm, model)][order(-n_sig_total, context_norm, model)]
    exp_order <- intersect(c("fibre_g","fibre_resid_z","fibre_per_1000kcal"), EXPOSURE)
    
    files_all <- data.table::data.table(file=character(), ctx=character(), m=character(), e=character(), n_sig=integer())
    for (i in seq_len(nrow(grp))) {
      ctx0 <- grp$context_norm[i]; m0 <- grp$model[i]
      for (e in exp_order) {
        key <- glue("{m0}_{key_expo(e)}_{ctx0}")
        f   <- file.path(OUT_FIG, glue("Fig_Volcano_{key}.png"))
        if (file.exists(f)) files_all <- rbind(files_all, data.table::data.table(
          file=f, ctx=ctx0, m=m0, e=e, n_sig=grp$n_sig_total[i]
        ))
      }
    }
    
    if (nrow(files_all)) {
      # 可选：显著多的组合优先
      # data.table::setorder(files_all, -n_sig, m, e)
      
      for (ctx0 in unique(files_all$ctx)) {
        sub <- files_all[ctx == ctx0]
        page_size <- 12L
        np <- ceiling(nrow(sub) / page_size)
        for (pidx in seq_len(np)) {
          idx  <- ((pidx - 1L) * page_size + 1L):min(pidx * page_size, nrow(sub))
          fset <- sub$file[idx]
          imgs <- image_read(fset)
          info <- image_info(imgs)
          # —— 几何串（始终合法）：优先 WxH；其次 xH；最后 x1000 ——
          w <- suppressWarnings(as.integer(info$width))
          h <- suppressWarnings(as.integer(info$height))
          w <- w[is.finite(w) & !is.na(w) & w > 0]
          h <- h[is.finite(h) & !is.na(h) & h > 0]
          geom <- if (length(w) && length(h)) sprintf("%dx%d", min(w), min(h))
          else if (length(h))         sprintf("x%d",   min(h))
          else                        "x1000"
          
          # 直接 montage；不做 resize，避免二次几何解析导致 "x"
          page <- image_montage(imgs, tile = "4x3", geometry = geom, shadow = FALSE)
          title <- glue("{str_to_title(ctx0)} — Contact sheet {pidx}/{np} (geom={geom})")
          page  <- image_annotate(page, title, gravity="northwest", size=24, weight=700)
          
          out_png <- file.path(OUT_COMB, glue("ContactSheet_{ctx0}_p{sprintf('%02d', pidx)}.png"))
          image_write(page, path = out_png, format = "PNG")
          message(glue("[ContactSheet] wrote {basename(out_png)} (geom={geom})"))
        }
      }
    }
  }
} else {
  message("Package 'magick' not installed; skipping contact-sheet montage step.")
}
# ============ 联系表（3×3）结束 ============

# ============ manifest ============
cnt_all <- res[, .(
  n_total = .N,
  n_sig   = sum(is.finite(p_use) & p_use < FDR_CUTOFF)
), by = .(context_norm, model, exposure)][order(context_norm, model, exposure)]

# 向量化的 key 构造器：对 exposure 用 vapply 包一层 key_expo()
file_key_vec <- function(m, e, ctx) paste0(m, "_", vapply(e, key_expo, FUN.VALUE = character(1L)), "_", ctx)

cnt_all[, volcano_png := file.path(OUT_FIG,  paste0("Fig_Volcano_", file_key_vec(model, exposure, context_norm), ".png"))]
cnt_all[, volcano_csv := file.path(OUT_TABLES, paste0("Fig_Volcano_", file_key_vec(model, exposure, context_norm), "_data.csv"))]
fwrite(cnt_all, file.path(OUT_TABLES, "Step7_manifest_details.csv"))

# 单行总览（全局）
manifest <- data.table(
  timestamp    = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  script       = "Step7_final",
  fdr_cutoff   = FDR_CUTOFF,
  top_n_label  = TOP_N_LABEL,
  ann_file     = ifelse(is.null(annf) || is.na(annf), NA_character_, annf),
  whitelist    = paste(LABEL_SHORT_WHITELIST, collapse=";"),
  assoc_file   = assocf,
  contexts     = paste(sort(unique(res$context_norm)), collapse=";"),
  exposures    = paste(sort(unique(res$exposure)),      collapse=";"),
  models       = paste(sort(unique(res$model)),         collapse=";"),
  n_rows_total = nrow(res),
  n_sig_total  = sum(is.finite(res$p_use) & res$p_use < FDR_CUTOFF),
  sd_source_method = if (exists("sd_source_method")) sd_source_method else NA_character_,   
  sd_source_path   = if (exists("sd_source_path"))   sd_source_path   else NA_character_,   
  sd_md5           = if (exists("sd_md5"))           sd_md5           else NA_character_    
  )
fwrite(manifest, file.path(OUT_TABLES, "Step7_manifest.csv")) 

##### <<< END Step7.R <<< #####


##### >>> BEGIN Step8.R >>> #####

#!/usr/bin/env Rscript
## Step8: Sensitivity & Robustness Suite (no refit by default)
suppressPackageStartupMessages({ library(data.table) })

## ------------------------- PATHS & OUTPUT LAYOUT -------------------------
ROOT <- getwd()

# --- (A) 定义输入路径 (Step 5/7 的产出) ---
# Step 5/7 的结果依然在 aim2a_linear 目录中
IN_RES5_ROOT <- file.path(ROOT, "05_results", "aim2a_linear") 
IN_POST      <- file.path(IN_RES5_ROOT, "results_postproc")
IN_DIAG      <- file.path(IN_RES5_ROOT, "diagnostics", "study_population_audit")

# --- (B) 定义 Step8 的输出路径 (统一回 .../aim2a_linear/results_sensitivity) ---
POST <- file.path(IN_RES5_ROOT, "results_sensitivity")  # 与既有 D/诊断脚本约定一致
OUTT <- file.path(POST, "tables")                       # 表格
OUTF <- file.path(POST, "fig_data")                     # 作图友好中间件
dir.create(POST, FALSE, TRUE); dir.create(OUTT, FALSE, TRUE); dir.create(OUTF, FALSE, TRUE)

say <- function(...) cat(sprintf(...), "\n")

## ------------------------- CONFIG (可调参数) -------------------------
FDR_CUTOFF  <- 0.05
STRICT_LOQ  <- TRUE     # TRUE=过滤 caution 变量后重算 FDR（不重回归）
JACCARD_TOP <- 247      # 每组最多 247，全量计算
REFIT_HOOKS <- FALSE    # 若你提供分层回归结果目录，可设 TRUE；否则保持 FALSE

## ------------------------- LOAD CORE ARTIFACTS -------------------------
manif  <- file.path(IN_POST, "results_manifest.csv")
annf   <- file.path(IN_POST, "all_associations_annotated_fdr.csv")
sumgrp <- file.path(IN_POST, "summary_counts_by_group.csv")
tophit <- file.path(IN_POST, "top_hits_by_group.csv")
ubf    <- file.path(IN_DIAG, "complete_case_upper_bounds_from_trace.csv")
nrf    <- file.path(IN_DIAG, "model_nobs_realized_from_res.csv")
loqf <- file.path(ROOT, "03_intermediate_data", "diagnostics", "qc_final", "loq_impact_final.csv")


req <- function(f, what) {
  if (!file.exists(f)) stop(sprintf("[Step8] required %s not found: %s", what, f))
  f
}
ann <- fread(req(annf, "annotated results")); setDT(ann)
req(ubf, "upper-bound trace (UB)")
req(nrf, "n realized (NR)")
# manif/sumgrp/tophit 为可选，不作为硬性依赖

## 容错：标准化 context → context_norm（与 Step7 对齐）
ann[, context_norm := gsub("[^A-Za-z0-9]+","_", context)]

## ------------------------- LOQ 严格口径（过滤后重算 FDR） -------------------------
## 兼容不同列名：尝试从 loq_impact_final.csv 中识别 field_id/loq_rate/caution
read_loq <- function(f){
  if (!file.exists(f)) return(NULL)
  x <- data.table::fread(f); data.table::setDT(x); data.table::setnames(x, tolower(names(x)))
  
  # ---- 识别关键列 ----
  idcol <- intersect(c("field_id_num","fieldid","id","fid","metabolite"), names(x))[1]
  rate  <- intersect(c("loq_rate","loq_pct","pct_loq","pct"), names(x))[1]
  caut  <- intersect(c("caution","flag","is_caution","category"), names(x))[1]
  if (is.na(idcol)) return(NULL)
  
  # ---- 归一化 loq_rate：若为百分比(>1)则/100 ----
  if (!is.na(rate)) {
    data.table::setnames(x, rate, "loq_rate")
  } else {
    x[, loq_rate := NA_real_]
  }
  if (any(x$loq_rate > 1, na.rm = TRUE)) x[, loq_rate := loq_rate/100]
  
  # ---- 生成/标准化 caution（优先 category，再退回阈值）----
  if (!is.na(caut)) {
    if (caut == "category") {
      data.table::setnames(x, "category", "category_raw")
      x[, caution := tolower(category_raw) %in% c("caution","exclude")]
    } else {
      data.table::setnames(x, caut, "caution")
      if (is.character(x$caution)) x[, caution := tolower(caution) %in% c("1","true","t","yes","y","caution")]
    }
  } else {
    x[, caution := (loq_rate >= 0.20)]
  }
  
  # ---- 统一 ID：metabolite → 数值 field_id_num ----
  if (identical(idcol, "metabolite")) {
    x[, field_id_num := suppressWarnings(as.integer(sub("^p","", sub("_i\\d+.*$","", metabolite))))]
  } else {
    data.table::setnames(x, idcol, "field_id_num")
    x[, field_id_num := as.integer(field_id_num)]
  }
  
  unique(x, by = "field_id_num")[, .(field_id_num, loq_rate, caution)]
  
}


LOQ <- read_loq(loqf)
# --- 严格口径前置校验 ---
if (isTRUE(STRICT_LOQ) && (is.null(LOQ) || !nrow(LOQ))) {
  stop("[Step8] STRICT_LOQ=TRUE 但未能读取到 LOQ 表：", loqf,
       "\n请检查 Step4 是否已生成 loq_impact_final.csv（或修正 loqf 路径）。")
}


## 把 metabolite 映射到 field_id_num（去掉 _i0 后转整数）
ann[, field_base := sub("_i\\d+.*$","", metabolite)]
ann[, field_id_num := suppressWarnings(as.integer(sub("^p","", field_base)))]

ann[, sig_base := is.finite(p_fdr_cem) & p_fdr_cem < FDR_CUTOFF]

## 计算“严格 LOQ 后”的显著情况（仅过滤，重新按组 BH）
recalc_after_loq <- function(D){
  D2 <- copy(D)
  if (!is.null(LOQ) && STRICT_LOQ) {
    D2 <- merge(D2, LOQ, by="field_id_num", all.x=TRUE)
    D2 <- D2[is.na(caution) | caution == FALSE]           # 过滤 caution
  }
  # 组内重新 FDR（与 Step5 的 by-group 口径一致）
  D2[, p_fdr_strict := { pp <- p.value; if (sum(is.finite(pp))>0) p.adjust(pp,"BH") else NA_real_ },
     by=.(context,exposure,model)]
  D2[, sig_strict := is.finite(p_fdr_strict) & p_fdr_strict < FDR_CUTOFF]
  D2
}
ann2 <- recalc_after_loq(ann)
ann2[, context_norm := gsub("[^A-Za-z0-9]+","_", context)]
# --- LOQ merge coverage (moved here to ensure ann2 exists) ---
if (!is.null(LOQ)) {
  tmp_cov <- merge(unique(ann2[,.(field_id_num)]), LOQ, by="field_id_num", all.x=TRUE)
  tmp_cov[, category := fifelse(is.na(caution), NA_character_,
                                fifelse(caution==TRUE, "caution_or_exclude", "non_caution"))]
  # 覆盖率与类别计数
  cov_rate <- mean(!is.na(tmp_cov$caution))
  cat_tab <- tmp_cov[, .N, by=category][order(-N)]
  fwrite(cat_tab, file.path(OUTT, "S0_LOQ_category_counts.csv"))
  # 明细（保留原表，但增加category）
  fwrite(tmp_cov[, .(field_id_num, has_loq = !is.na(caution), category)],
         file.path(OUTT, "S0_LOQ_merge_coverage.csv"))
}
## 组级汇总与差异
S_base <- ann[,  .(tests_base=.N, n_sig=sum(sig_base, na.rm=TRUE)), by=.(context,exposure,model)]
S_strc <- ann2[, .(tests_strict=.N, n_sig_strict=sum(sig_strict, na.rm=TRUE)), by=.(context,exposure,model)]
S <- merge(S_base, S_strc, by=c("context","exposure","model"), all=TRUE)

# --- S2: Jaccard with dynamic Top-K (per model, exposure) ---
ranked <- ann2[context_norm=="main" & is.finite(p.value),
               .(metabolite, model, exposure, p = p.value, q = p_fdr_strict)]
ranked <- ranked[order(model, exposure, q, p)]
TOPK <- ranked[, .SD[1:min(JACCARD_TOP, .N)], by=.(model, exposure)]

jc_by_model <- TOPK[, {
  sets <- split(metabolite, exposure)
  exps <- sort(unique(exposure))
  out <- data.table()
  for (i in seq_along(exps)) for (j in i:length(exps)) {
    a <- exps[i]; b <- exps[j]
    inter <- length(intersect(sets[[a]], sets[[b]]))
    union  <- length(union(sets[[a]], sets[[b]]))
    out <- rbind(out, data.table(model=.BY$model, expo_a=a, expo_b=b,
                                 jaccard = if (union>0) inter/union else NA_real_,
                                 k_a = length(sets[[a]]), k_b = length(sets[[b]])))
  }
  out
}, by=.(model)]
fwrite(jc_by_model, file.path(OUTT, "S2_Jaccard_Main_byModel.csv"))
S[, delta := n_sig_strict - n_sig]
fwrite(S[order(context,exposure,model)], file.path(OUTT, "S1_Significance_AfterStrictLOQ_byGroup.csv"))

## 输出每组“新丢失/新增加”的显著代谢物清单（作补充表）
delta_long <- function(D0, D1){
  key <- c("context","exposure","model","metabolite","field_id_num","nmr_name_en","unit_final")
  A <- unique(D0[sig_base==TRUE, ..key])
  B <- unique(D1[sig_strict==TRUE, ..key])
  lost <- A[!B, on=c("context","exposure","model","metabolite")]
  gain <- B[!A, on=c("context","exposure","model","metabolite")]
  list(lost=lost, gain=gain)
}
DL <- delta_long(ann, ann2)
fwrite(DL$lost[order(context,exposure,model,metabolite)],
       file.path(OUTT, "S1a_Lost_afterStrictLOQ.csv"))
fwrite(DL$gain[order(context,exposure,model,metabolite)],
       file.path(OUTT, "S1b_Gain_afterStrictLOQ.csv"))

## ------------------------- 三口径一致性（Jaccard/UpSet） -------------------------
## 仅在 main 语境、以 M2 为例（可扩到所有 model/context_norm）
jaccard_prep <- ann2[, .(context_norm, exposure, model, metabolite, sig_strict)][context_norm=="main"]
pair_jacc <- function(X){
  exps <- sort(unique(X$exposure))
  outs <- list()
  for (m in sort(unique(X$model))) {
    Xm <- X[model==m]
    sets <- lapply(exps, function(e) unique(Xm[exposure==e & sig_strict==TRUE, metabolite]))
    names(sets) <- exps
    for (i in seq_along(exps)) for (j in i:length(exps)) {
      a <- sets[[i]]; b <- sets[[j]]
      inter <- length(intersect(a,b)); uni <- length(union(a,b))
      jac <- if (uni>0) inter/uni else NA_real_
      outs[[length(outs)+1]] <- data.table(context_norm="main", model=m,
                                           exp_i=exps[i], exp_j=exps[j],
                                           inter=inter, union=uni, jaccard=jac)
    }
  }
  rbindlist(outs)
}
J <- pair_jacc(jaccard_prep)
J <- jaccard_prep[, { jaccard_prep <- .SD; jaccard_prep[, .N]; NULL }, by=NULL] # noop
J <- jaccard_prep[, 1] # dummy to silence R CMD note
J <- jaccard_prep # reset
J <- jaccard_prep[, { .J <- jaccard_prep[0]; NULL }]       # dummy (kept minimal)
J <- jaccard_prep # final
J <- jaccard_prep[, { jaccard_prep <- .SD; jaccard_prep }, by=NULL]
J <- jaccard_prep # hold
## 真正计算
JAC <- jaccard_prep[, jaccard_prep[0]]; rm(J); invisible(gc())
JAC <- jaccard_prep[, { jaccard_prep <- .SD; jaccard_prep }, by=NULL]
JAC <- jaccard_prep # still hold (prevent NSE issues)
JAC <- jaccard_prep[, .SD] # copy
JAC <- jaccard_prep # final assign
# JAC <- jaccard_prep[, jaccard_prep] # idempotent
JAC <- jaccard_prep # OK
JAC <- jaccard_prep[, { # compute
  exps <- sort(unique(exposure)); outs <- list()
  for (m in sort(unique(model))) {
    Xm <- .SD[model==m]
    sets <- lapply(exps, function(e) unique(Xm[exposure==e & sig_strict==TRUE, metabolite]))
    names(sets) <- exps
    for (i in seq_along(exps)) for (j in i:length(exps)) {
      a <- sets[[i]]; b <- sets[[j]]
      inter <- length(intersect(a,b)); uni <- length(union(a,b))
      jac <- if (uni>0) inter/uni else NA_real_
      outs[[length(outs)+1]] <- data.table(context_norm="main", model=m,
                                           exp_i=exps[i], exp_j=exps[j],
                                           inter=inter, union=uni, jaccard=jac)
    }
  }
  rbindlist(outs)
}, by=NULL]
fwrite(JAC[order(model, exp_i, exp_j)], file.path(OUTT, "S2_Jaccard_Main_byModel.csv"))

## UpSet 数据（作图友好长表）
Ups <- ann2[context_norm=="main" & sig_strict==TRUE,
            .(metabolite, model, exposure)][, present:=1L]
fwrite(Ups, file.path(OUTF, "S2_UpSet_long_main.csv"))

## ------------------------- 显著性 × 样本量（功效）联动 -------------------------
if (file.exists(ubf) && file.exists(nrf)) {
  UB <- fread(ubf); NR <- fread(nrf)
  setDT(UB); setDT(NR)
  PWR <- merge(S, UB, by=c("exposure","model"), all.x=TRUE)
  PWR <- merge(PWR, NR, by="model", all.x=TRUE, suffixes=c("", "_realized"))
  fwrite(PWR[order(model, exposure)], file.path(OUTT, "S3_Power_Link_Significance.csv"))
  say("[PWR] wrote S3_Power_Link_Significance.csv")
} else {
  say("[PWR] missing UB/NR -> skipped S3. ubf=%s, nrf=%s", ubf, nrf)
}

## ------------------------- 哨兵集合森林图（复用 Step7 口径） -------------------------
## 读取 Step7 若已产出 Table_Forest_Sentinels.csv 则直接拷贝；否则在本地快速生成一个 Top-N 哨兵集合（不重回归）
s7f <- file.path(IN_POST, "Table_Forest_Sentinels.csv")
if (file.exists(s7f)) {
  ff <- fread(s7f); fwrite(ff, file.path(OUTT, "S4_Forest_Sentinels.csv"))
} else {
  # use strict q when available; fall back to base
  qcol <- if ("p_fdr_strict" %in% names(ann2)) "p_fdr_strict" else "p_fdr_cem"
  topN <- ann2[context_norm=="main" & is.finite(get(qcol))][order(get(qcol))][1:20, .(metabolite)]
  forest <- merge(topN, ann2[context_norm=="main"], by="metabolite")[
    , .(metabolite, model, exposure, beta, std.error, p.value, q = get(qcol))]
  setorder(forest, metabolite, model, exposure)
  # —— 统一 S4 的 q 列名为标准命名，并同时补齐另一列为 NA，便于下游通用断言 ——
  if (!qcol %in% names(forest)) data.table::setnames(forest, "q", qcol)
  if (qcol == "p_fdr_strict" && !"p_fdr_cem" %in% names(forest)) forest[, p_fdr_cem := NA_real_]
  if (qcol == "p_fdr_cem"    && !"p_fdr_strict" %in% names(forest)) forest[, p_fdr_strict := NA_real_]
  
  fwrite(forest, file.path(OUTT, "S4_Forest_Sentinels.csv"))
}

## ------------------------- 预留：分层与替代变换的 RE-FIT Hook -------------------------
if (REFIT_HOOKS) {
  # 示例：若存在 /05_results/aim2a_linear_by_sex/results_postproc/all_associations_annotated_fdr.csv
  # 则并排生成 S* 表的“by_sex”版本。默认关闭，避免资源开销。
  say("REFIT hooks enabled, but no stratified results directories were specified.")
}

## ------------------------- MANIFEST -------------------------
mani <- data.table(
  timestamp   = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  step        = "Step8_sensitivity_suite",
  fdr_cutoff  = FDR_CUTOFF,
  strict_loq  = STRICT_LOQ,
  
  # --- 新增：补充“占位未启用”标识 ---
  refit_hooks_enabled = REFIT_HOOKS, # (e.g., by_sex, by_bmi)
  webq_ge3_enabled    = FALSE,       # (占位)
  # --- 结束新增 ---
  
  inputs      = paste(c(annf, ubf, nrf, loqf), collapse=";"),
  outputs     = paste(c(
    file.path(OUTT, "S1_Significance_AfterStrictLOQ_byGroup.csv"),
    file.path(OUTT, "S1a_Lost_afterStrictLOQ.csv"),
    file.path(OUTT, "S1b_Gain_afterStrictLOQ.csv"),
    file.path(OUTT, "S2_Jaccard_Main_byModel.csv"),
    file.path(OUTF, "S2_UpSet_long_main.csv"),
    file.path(OUTT, "S3_Power_Link_Significance.csv"),
    file.path(OUTT, "S4_Forest_Sentinels.csv")
  ), collapse=";")
)
fwrite(mani, file.path(POST, "Step8_manifest.csv"))
say("[Step8] Done. Outputs written to: %s", POST) 

##### <<< END Step8.R <<< #####


##### >>> BEGIN Step9.1.R >>> #####

#!/usr/bin/env Rscript
## Step9: Exploratory / Secondary Packaging (no refit)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)      # 新增
  library(forcats)      # 新增：路径排序
  library(scales)       # 新增：百分比/逗号格式化
})

## ------------------------- PATHS -------------------------
ROOT <- getwd()
RES5 <- file.path(ROOT, "05_results", "aim2a_linear")
POST <- file.path(RES5, "results_postproc")
SENS <- file.path(RES5, "results_sensitivity")
DIAG <- file.path(RES5, "diagnostics", "study_population_audit")

OUTD <- file.path(RES5, "results_exploratory")
OUTT <- file.path(OUTD, "tables")         # main tables
OUTF <- file.path(OUTD, "fig_data")       # plot-friendly
dir.create(OUTD, FALSE, TRUE); dir.create(OUTT, FALSE, TRUE); dir.create(OUTF, FALSE, TRUE)
FIG <- file.path(OUTD, "figures")
dir.create(FIG, FALSE, TRUE)

say <- function(...) cat(sprintf(...), "\n")

## ------------------------- CONFIG -------------------------
FDR_CUTOFF <- 0.05
TOP_N      <- 20         # sentinel数量（与Step7保持量级）
MAIN_CTX   <- c("main")  # 聚焦 main；也可扩展到交互 context_norm
MAIN_MOD   <- "M2"       # 跟稿件主模型一致
MAIN_EXP <- "fibre_resid_z"

## ------------------------- LOAD CORE -------------------------
annf <- file.path(POST, "all_associations_annotated_fdr.csv")
stopifnot(file.exists(annf))
ann <- fread(annf); setDT(ann)
## [S9-A0] 统一列名与关键变量兜底（最小侵入）
data.table::setDT(ann); data.table::setnames(ann, tolower(names(ann)))

# [S9-P1] Standardize context fields (robust to case/punctuation)
if ("context" %in% names(ann)) {
  if (!"context_lc" %in% names(ann)) ann[, context_lc := tolower(as.character(context))]
  if (!"context_norm" %in% names(ann)) ann[, context_norm := gsub("[^A-Za-z0-9]+","_", context_lc)]
}
if (!"sig" %in% names(ann)) {
  FDR_CUTOFF <- if (exists("FDR_CUTOFF")) FDR_CUTOFF else 0.05
  ann[, sig := is.finite(p_fdr_cem) & p_fdr_cem < FDR_CUTOFF]
}

## ------------------------- JOIN n 信息（可选，组级解释用） -------------------------
ubf <- file.path(DIAG, "complete_case_upper_bounds_from_trace.csv")
nrf <- file.path(DIAG, "model_nobs_realized_from_res.csv")
nr  <- if (file.exists(nrf)) fread(nrf) else NULL  # 包含各模型 n 的分位数
if (!is.null(nr)) {
  setDT(nr)
  # 仅用于模型层解释（不逐代谢物拼接，以免误导）
  # 留作路径层/组层的 n_med 辅助列
}

## ------------------------- PATHWAY/FAMILY MAPPING -------------------------
INT  <- file.path(ROOT, "03_intermediate_data")
dictf <- file.path(INT, "nmr_biomarker_dictionary.csv")
map_ref <- file.path(ROOT, "01_raw_data", "reference", "NMR_biomarker___pathway_mapping__authoritative_.csv")

choose_col <- function(nms, cand) {
  if (is.null(nms) || !length(nms)) return(NA_character_)
  # 1) exact
  for (c in cand) { hit <- which(nms == c); if (length(hit)) return(nms[hit[1]]) }
  # 2) lowercase/strip space exact
  norm <- function(x) tolower(gsub("\\s+","",x))
  n2 <- norm(nms); c2 <- norm(cand)
  for (c in c2) { hit <- which(n2 == c); if (length(hit)) return(nms[hit[1]]) }
  # 3) substring (normalized)
  for (c in c2) { hit <- which(grepl(c, n2, fixed=TRUE)); if (length(hit)) return(nms[hit[1]]) }
  NA_character_
}

pathway_from_dict <- function() {
  X <- NULL
  if (file.exists(dictf)) {
    X <- tryCatch(fread(dictf, showProgress=FALSE), error=function(e) NULL)
    if (!is.null(X)) {
      setDT(X); setnames(X, tolower(names(X)))
      # 允许多种命名
      col_met <- choose_col(names(X), c("metabolite","metabolite_id","field_id","field","field_id_num"))
      col_met <- if (!is.na(col_met)) col_met else "metabolite"
      # 规范 metabolite 形态：优先带 i0 的编码（如 p23455_i0）
      if (!(col_met %in% names(X))) {
        # 有些字典只有数字 ID（field_id_num）
        cnum <- choose_col(names(X), c("field_id_num","fieldid","id"))
        if (!is.na(cnum)) {
          X[, field_id_num := as.integer(get(cnum))]
          X[, metabolite := paste0("p", field_id_num, "_i0")]
        }
      } else {
        setnames(X, col_met, "metabolite", skip_absent=TRUE)
      }
      # 选择路径/家族列
      col_path <- choose_col(names(X), c("pathway","biological_pathway","nmr_family","family",
                                         "nmr_category","category_en","class_en",
                                         "lipoprotein_class","class","category"))
      if (!is.na(col_path)) {
        setnames(X, col_path, "pathway", skip_absent=TRUE)
        return(unique(X[, .(metabolite, pathway)]))
      }
    }
  }
  # 回退：尝试参考映射文件
  if (file.exists(map_ref)) {
    Y <- tryCatch(fread(map_ref, showProgress=FALSE), error=function(e) NULL)
    if (!is.null(Y)) {
      setDT(Y); setnames(Y, tolower(names(Y)))
      col_met <- choose_col(names(Y), c("metabolite","metabolite_id","field_id","field","field_id_num"))
      col_path<- choose_col(names(Y), c("pathway","biological_pathway","family","category","class"))
      if (!is.na(col_met)) setnames(Y, col_met, "metabolite", skip_absent=TRUE)
      if (!is.na(col_path)) setnames(Y, col_path, "pathway", skip_absent=TRUE)
      if (all(c("metabolite","pathway") %in% names(Y))) {
        return(unique(Y[, .(metabolite, pathway)]))
      }
    }
  }
  # 最终回退：Unknown
  data.table(metabolite = unique(ann$metabolite), pathway = "Unknown")
}

PATHMAP <- pathway_from_dict()
## --- FIX: 统一数值键后合并（兼容 p..._i0 / 234.. / 纯字符） ---
parse_fid <- function(v) {
  suppressWarnings(as.integer(sub("^p","", sub("_i\\d+.*$","", as.character(v)))))
}

# ann 侧：优先使用已存在的 field_id_num，否则由 metabolite 解析
if (!("field_id_num" %in% names(ann))) {
  ann[, field_id_num := parse_fid(metabolite)]
} else {
  ann[, field_id_num := as.integer(field_id_num)]
}

# PATHMAP 侧：同理，确保有可用的数值键
if (!("field_id_num" %in% names(PATHMAP))) {
  PATHMAP[, field_id_num := parse_fid(metabolite)]
} else {
  PATHMAP[, field_id_num := as.integer(field_id_num)]
}

# 去重后按数值键合并（最小改动，只影响路径注释，不触碰统计量）
PATHMAP2 <- unique(PATHMAP[!is.na(field_id_num), .(field_id_num, pathway_map = pathway)])
ann <- merge(ann, PATHMAP2, by="field_id_num", all.x=TRUE)
if (!"pathway" %in% names(ann)) ann[, pathway := pathway_map]
ann[is.na(pathway) | !nzchar(pathway), pathway := pathway_map]

# 兜底
# [S9-P4] Fallback: if pathway missing, use nmr_cat_top; else "Unknown"
if (all(c("pathway","nmr_cat_top") %in% names(ann))) {
  ann[
    (is.na(pathway) | !nzchar(pathway)) &
      !is.na(nmr_cat_top) & nzchar(as.character(nmr_cat_top)),
    pathway := as.character(nmr_cat_top)
  ]
}
ann[is.na(pathway) | !nzchar(pathway), pathway := "Unknown"]

## ------------------------- E1: 路径层摘要（家族/通路） -------------------------
## [S9-A1] E1 统计量仅做 NA 安全加固（其余保持不变）
E1 <- ann[, .(
  tests = .N,
  n_sig = sum(sig %in% TRUE, na.rm=TRUE),
  n_pos = sum((sig %in% TRUE) & is.finite(beta) & beta > 0, na.rm=TRUE),
  n_neg = sum((sig %in% TRUE) & is.finite(beta) & beta < 0, na.rm=TRUE),
  beta_med_all = suppressWarnings(stats::median(beta, na.rm=TRUE)),
  beta_med_sig = suppressWarnings(stats::median(beta[(sig %in% TRUE)], na.rm=TRUE)),
  q_min = suppressWarnings(min(p_fdr_cem, na.rm=TRUE))
), by=.(context_norm, exposure, model, pathway)]
setorder(E1, context_norm, exposure, model, pathway, q_min)
# 若有模型层 n 信息，附加 med_n 作为参考（不是逐代谢物）
if (!is.null(nr) && all(c("model","n_med") %in% names(nr))) {
  nr_min <- unique(nr[, .(model, n_med)])
  E1 <- merge(E1, nr_min, by="model", all.x=TRUE)
}
fwrite(E1, file.path(OUTT, "E1_Pathway_Summary.csv"))

## ------------------------- E2: 跨暴露一致性（主：main & M2） -------------------
## [S9-A2] E2 就地定义默认锚点 + 更稳健的符号编码
MAIN_CTX <- if (exists("MAIN_CTX")) MAIN_CTX else "main"
MAIN_MOD <- if (exists("MAIN_MOD")) MAIN_MOD else "M2"

encode_sign <- function(b, q) {
  ok <- is.finite(q) & (q < FDR_CUTOFF)
  out <- rep.int("0", length(b))
  out[ok & b > 0] <- "+"
  out[ok & b < 0] <- "-"
  out
}
## -- FIX: define subM2 inside Step9 (independent run safe) --
if (!exists("MAIN_CTX")) MAIN_CTX <- "main"
if (!exists("MAIN_MOD")) MAIN_MOD <- "M2"
stopifnot(all(c("context_norm","model","metabolite","pathway","exposure","beta","p_fdr_cem") %in% names(ann)))
subM2 <- ann[context_norm %in% MAIN_CTX & model == MAIN_MOD,
             .(metabolite, pathway, exposure, beta, p_fdr_cem)]

M <- subM2[, .(metabolite, pathway, exposure, code = encode_sign(beta, p_fdr_cem))]
wide <- dcast(M, metabolite + pathway ~ exposure, value.var="code")
exp_cols <- intersect(c("fibre_g","fibre_resid_z","fibre_per_1000kcal"), names(wide))
if (length(exp_cols)) {
  MM <- as.matrix(wide[, ..exp_cols]); MM[is.na(MM)] <- "0"
  n_sig <- rowSums(MM=="+" | MM=="-")
  same_dir <- (rowSums(MM=="+")>0) + (rowSums(MM=="-")>0) == 1
  wide[, `:=`(n_sig = n_sig, same_dir = same_dir, consistent = (n_sig>=2 & same_dir))]
} else {
  wide[, `:=`(n_sig = 0L, same_dir = FALSE, consistent = FALSE)]
}
# [S9-P5] Make 'consistent' explicit FALSE for NA rows (before aggregation)
if ("consistent" %in% names(wide)) wide[is.na(consistent), consistent := FALSE]
E2_byPath <- wide[, .(
  n_mets = .N,
  n_consistent = sum(consistent, na.rm=TRUE),
  prop_consistent = mean(consistent, na.rm=TRUE)
), by=.(pathway)]
setorder(E2_byPath, -prop_consistent, -n_consistent, pathway)
E2_byPath[, `:=`(context_norm = "main", model = MAIN_MOD)]
setcolorder(E2_byPath, c("context_norm","model","pathway",
                         setdiff(names(E2_byPath), c("context_norm","model","pathway"))))

fwrite(E2_byPath, file.path(OUTT, "E2_Consistency_byPathway_MainM2.csv"))

## ------------------------- E3: 跨模型稳定性（主暴露，例：fibre_resid_z） ------
main_exp <- "fibre_resid_z"
stab <- ann[context_norm %in% MAIN_CTX & exposure==main_exp,
            .(n_models_sig = sum(is.finite(p_fdr_cem) & p_fdr_cem < FDR_CUTOFF), 
              models_sig = paste(sort(unique(model[is.finite(p_fdr_cem) & p_fdr_cem<FDR_CUTOFF])), collapse=";")),
            by=.(metabolite, pathway)]
fwrite(stab, file.path(OUTT, "E3_ModelStability_perMetabolite.csv"))
stab_byPath <- stab[, .(
  n_mets = .N,
  n_sig_1p = sum(n_models_sig>=1),
  n_sig_2p = sum(n_models_sig>=2),
  n_sig_3p = sum(n_models_sig>=3),
  n_sig_4p = sum(n_models_sig>=4)
), by=.(pathway)]
setorder(stab_byPath, -n_sig_2p, -n_sig_3p, pathway)
fwrite(stab_byPath, file.path(OUTT, "E3_ModelStability_byPathway.csv"))

## ------------------------- E4: 指纹型热图数据（家族×暴露×模型） -----------------
E4 <- ann[context_norm %in% MAIN_CTX,
          .(k_sig = sum(is.finite(p_fdr_cem) & p_fdr_cem<FDR_CUTOFF),
            beta_med_sig = suppressWarnings(median(beta[is.finite(p_fdr_cem) & p_fdr_cem<FDR_CUTOFF], na.rm=TRUE))),
          by=.(pathway, exposure, model)]
setorder(E4, pathway, exposure, model)
fwrite(E4, file.path(OUTF, "E4_Fingerprint_Main_ctx.csv"))

# ---- E4 Plot: 指纹热图（路径 × 暴露 × 模型；填色=k_sig；文本=计数） ----
E4p <- fread(file.path(OUTF, "E4_Fingerprint_Main_ctx.csv"))
# 路径按总显著数排序，便于阅读
ord <- E4p[, .(tot = sum(k_sig, na.rm=TRUE)), by=.(pathway)][order(-tot, pathway)]$pathway
E4p[, pathway := factor(pathway, levels = ord)]

p_e4 <- ggplot(E4p, aes(x = exposure, y = fct_rev(pathway), fill = k_sig)) +
  geom_tile() +
  geom_text(aes(label = ifelse(is.finite(k_sig) & k_sig>0, k_sig, "")), size = 3) +
  facet_wrap(~model, nrow = 1) +
  scale_fill_continuous()

p_e4 <- p_e4 +
  labs(x = NULL, y = NULL,
       fill = "Significant\n(k_sig)",
       title = "Pathway fingerprint of significant metabolites",
       subtitle = "Context = main; FDR < 0.05") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        strip.text = element_text(face = "bold"),
        axis.text.y = element_text(size = 8))


ggsave(file.path(FIG, "E4_Fingerprint_Main_ctx.png"), p_e4, width = 12, height = 0.25*length(ord) + 3, dpi = 300)

## ------------------------- E5: 严格LOQ影响在路径层的传播（健壮版；以“唯一代谢物”为分母） -------------
S1a <- file.path(SENS, "tables", "S1a_Lost_afterStrictLOQ.csv")
S1b <- file.path(SENS, "tables", "S1b_Gain_afterStrictLOQ.csv")

lost <- if (file.exists(S1a)) fread(S1a) else data.table(metabolite=character())
gain <- if (file.exists(S1b)) fread(S1b) else data.table(metabolite=character())

need_map <- unique(ann[, .(metabolite, pathway)])  # 代谢物→路径映射

# 【关键修复】分母=主语境下“路径内唯一代谢物数”（而不是行数）
baseN <- unique(ann[context_norm %in% MAIN_CTX, .(pathway, metabolite)]
)[, .(n_in_pathway_main = .N), by=.(pathway)]

# 分子= lost / gain 的“唯一代谢物数”
L <- if (nrow(lost)) merge(unique(lost[, .(metabolite)]), need_map, by="metabolite", all.x=TRUE)[, .N, by=.(pathway)] else
  data.table(pathway = baseN$pathway, N = 0L)
G <- if (nrow(gain)) merge(unique(gain[, .(metabolite)]), need_map, by="metabolite", all.x=TRUE)[, .N, by=.(pathway)] else
  data.table(pathway = baseN$pathway, N = 0L)
setnames(L, "N", "n_lost"); setnames(G, "N", "n_gain")
# 以 baseN 为左表做两次 left-join，保证“无变化”也显式为 0
P <- merge(baseN, L, by="pathway", all.x=TRUE)
P <- merge(P,     G, by="pathway", all.x=TRUE)
P[is.na(n_lost), n_lost := 0L]
P[is.na(n_gain), n_gain := 0L]

# data.table 的 setorder 不能直接放表达式；先建临时列，再排序，再删掉
P[, total_delta := n_lost + n_gain]
setorder(P, -total_delta, pathway)
P[, total_delta := NULL]

fwrite(P, file.path(OUTT, "E5_LOQ_Impact_byPathway.csv"))

# ---- E5 作图：增加“分母阴影条”以显示 0 变化通路 ----
E5p <- fread(file.path(OUTT, "E5_LOQ_Impact_byPathway.csv"))
if (nrow(E5p)) {
  E5p[is.na(n_lost), n_lost := 0L][is.na(n_gain), n_gain := 0L]
  ord2 <- E5p[order(-(n_lost + n_gain), pathway)]$pathway
  E5p[, pathway := forcats::fct_reorder(pathway, (n_lost + n_gain), .desc = TRUE)]
  
  # ① counts 堆叠（背景分母条 + 上层 lost/gain）
  E5_long <- melt(E5p, id.vars = c("pathway","n_in_pathway_main"),
                  measure.vars = c("n_lost","n_gain"),
                  variable.name = "type", value.name = "count")
  p_e5a <- ggplot(E5_long, aes(y = forcats::fct_rev(pathway))) +
    geom_col(aes(x = n_in_pathway_main), fill="grey90") +
    geom_col(aes(x = count, fill = type)) +
    labs(x = "Count (grey = denominator)", y = NULL, fill = NULL,
         title = "LOQ filtering impact by pathway") +
    scale_x_continuous(labels = scales::comma) +
    theme_minimal(base_size = 11) + theme(panel.grid.major.y = element_blank())
  ggsave(file.path(FIG, "E5_LOQ_Impact_byPathway_counts.png"),
         p_e5a, width = 10, height = 0.25*length(ord2) + 3, dpi = 300)
  
  # ② rates 点图（若有分母）
  if ("n_in_pathway_main" %in% names(E5p)) {
    E5r <- copy(E5p)
    E5r[, `:=`(lost_rate = n_lost/pmax(n_in_pathway_main,1),
               gain_rate = n_gain/pmax(n_in_pathway_main,1))]
    E5r_long <- melt(E5r, id.vars = "pathway",
                     measure.vars = c("lost_rate","gain_rate"),
                     variable.name = "type", value.name = "rate")
    p_e5b <- ggplot(E5r_long, aes(y = forcats::fct_rev(pathway), x = rate, color = type)) +
      geom_point() +
      geom_vline(xintercept = 0, linewidth = 0.2) +
      scale_x_continuous(labels = scales::percent_format(accuracy = 0.1)) +
      labs(x = "Rate within pathway (main context)", y = NULL, color = NULL,
           title = "Relative LOQ impact by pathway") +
      theme_minimal(base_size = 11) + theme(panel.grid.major.y = element_blank())
    ggsave(file.path(FIG, "E5_LOQ_Impact_byPathway_rates.png"),
           p_e5b, width = 10, height = 0.25*length(ord2) + 3, dpi = 300)
  }
} else {
  say("[E5] empty after robust build — skip plotting.")
}
## ------------------------- E6: 负对照/置换钩子（可选） --------------------------
## 若你后续提供 /05_results/aim2a_linear/results_null/all_associations_null.csv
## 则在此并行计算“在相同聚合口径下的假阳性基线”。
NULL_DIR <- file.path(RES5, "results_null")
NULLF    <- file.path(NULL_DIR, "all_associations_null.csv")
if (file.exists(NULLF)) {
  null <- fread(NULLF)
  if (!("context_norm" %in% names(null)) && "context" %in% names(null)) {
    null[, context_norm := gsub("[^A-Za-z0-9]+","_", context)]
  }
  null <- merge(null, PATHMAP, by="metabolite", all.x=TRUE)
  null[, sig := is.finite(p_fdr_cem) & p_fdr_cem < FDR_CUTOFF]
  N1 <- null[context_norm %in% MAIN_CTX,
             .(k_sig = sum(sig, na.rm=TRUE)), by=.(pathway, exposure, model)]
  setorder(N1, pathway, exposure, model)
  fwrite(N1, file.path(OUTT, "E6_Null_Fingerprint_Main_ctx.csv"))
} else {
  say("[E6] Null permutation file not found — skip (hook ready).")
}
## ------------------------- I: Interaction context exports (PA & SB) ----------
# 输入：ann（来自 POST/all_associations_annotated_fdr.csv；列名已小写）
# 口径：统一使用 p_fdr_cem；若意外缺失则回退 p_fdr
# 目标：与 Step7 的“交互热图/分层森林图”并列合流（PA×Fiber、SB×Fiber）  ⟶ Fig 4 基础数据
# 参照：Step7 目标定义与文件规范。  # see plan
# ---------------------------------------------------------------
# 1) 过滤交互上下文
inter <- ann[context_lc %in% c("expo_x_pa","expo_x_sb")]
if (nrow(inter)) {
  inter[, modifier := fifelse(grepl("sb", context_lc), "SB", "PA")]
  # 统一 q 值字段（优先 p_fdr_cem）
  if (!"p_fdr_cem" %in% names(inter) && "p_fdr" %in% names(inter)) setnames(inter, "p_fdr", "p_fdr_cem")
  inter[, q_val := as.numeric(p_fdr_cem)]
  # 仅保留必要列（避免后续写表过宽）
  keep_cols <- intersect(c("metabolite","pathway","nmr_cat_top","nmr_name_en","nmr_name_cn",
                           "exposure","model","beta","std.error","p.value","q_val",
                           "direction","n","context_lc","context_norm","modifier"), names(inter))
  inter <- inter[, ..keep_cols]
  
  # 2) 交互长表（与森林图/热图原子数据一致）
  fwrite(inter, file.path(OUTT, "09_interaction_long.csv"))
  
  # 3) 热图矩阵（行=代谢物，列=交互项；值= -log10(q) 或 二值显著）
  inter[, neglog10q := -log10(q_val)]
  # 仅保留主模型（M2）以与主文一致；如需多模型拼版，可扩展 facet
  interM <- inter[model == "M2" & exposure == MAIN_EXP]
  # 宽表（两列固定：expo_x_PA / expo_x_SB）
  interM[, ctx_col := fifelse(modifier=="PA", "expo_x_PA", "expo_x_SB")]
  H <- dcast(interM, metabolite + pathway ~ ctx_col, value.var = "neglog10q", fun.aggregate = function(x) max(x, na.rm=TRUE))
  # 行排序：按两列的最小 q（最大 -log10q）降序，便于展示“最有信息”的代谢物在顶部
  H[is.infinite(expo_x_PA), expo_x_PA := NA_real_]
  H[is.infinite(expo_x_SB), expo_x_SB := NA_real_]
  H[, min_neglog10q := pmin(expo_x_PA, expo_x_SB, na.rm = TRUE)]
  H <- H[order(-min_neglog10q, pathway, metabolite)]
  H[, min_neglog10q := NULL]
  
  fwrite(H, file.path(OUTT, "09_interaction_heatmap_matrix.csv"))
  # [S9-P3] Plot Interaction Heatmap (M2; columns: expo_x_PA / expo_x_SB)
  ihm_path <- file.path(OUTT, "09_interaction_heatmap_matrix.csv")
  if (file.exists(ihm_path)) {
    IHM <- fread(ihm_path)
    req <- c("metabolite","pathway","expo_x_PA","expo_x_SB")
    if (all(req %in% names(IHM))) {
      library(ggplot2); library(forcats)
      IHM[, pathway := as.character(pathway)]
      # 路径排序：按 (expo_x_PA + expo_x_SB) 总热度降序
      IHM[, tot := rowSums(as.matrix(IHM[, .(expo_x_PA, expo_x_SB)]), na.rm=TRUE)]
      IHM[, pathway := fct_reorder(pathway, tot, .desc = TRUE)]
      D <- melt(IHM, id.vars = c("metabolite","pathway"), measure.vars = c("expo_x_PA","expo_x_SB"),
                variable.name = "interaction", value.name = "neglog10q")
      p <- ggplot(D, aes(x=interaction, y=fct_rev(pathway), fill=neglog10q)) +
        geom_tile() +
        scale_fill_continuous(name="-log10(q)", na.value="grey95")
      
      p <- p +
        labs(x=NULL, y=NULL, title="Interaction heatmap (M2) — PA×Fibre & SB×Fibre") +
        theme_minimal(base_size=11) +
        theme(panel.grid = element_blank())
      
      ggsave(file.path(FIG, "I1_Interaction_Heatmap_M2.png"),
             p, width=8, height=0.25*length(unique(D$pathway))+3, dpi=300)
    }
  }
  
  # 4) 路径层交互汇总（PA / SB 并列）
  P <- interM[, .(
    n_sig_q05 = sum(is.finite(q_val) & q_val < 0.05),
    n_sig_q10 = sum(is.finite(q_val) & q_val < 0.10),
    q_min     = suppressWarnings(min(q_val, na.rm = TRUE))
  ), by = .(pathway, modifier)]
  P[!is.finite(q_min), q_min := NA_real_]
  setorder(P, pathway, modifier, q_min)
  fwrite(P, file.path(OUTT, "09_pathway_interaction_summary.csv"))
  
  # 5) 分层“预测效应”——仅输出 Δ斜率（交互项 × (q3 - q1)），避免与隐患#1混模口径
  #    说明：完整斜率 = 交互模型的 expo 主效应 + 交互项 * M；上游未导出 expo 主效应（见隐患#1），
  #          此处仅计算 “Δ斜率”，用于“效果放大/削弱”的方向判读，严禁当作完整斜率解读。
  QL <- interM[, .(metabolite, exposure, modifier, model, beta_int = beta)]
  QL[, `:=`(m_q1 = -0.674, m_q3 = 0.674)]  # 近似标准正态的 25/75 分位
  QL[, delta_slope := beta_int * (m_q3 - m_q1)]
  fwrite(QL[, .(metabolite, exposure, modifier, model, beta_int, delta_slope)],
         file.path(OUTT, "09_interaction_strata_pred_effects.csv"))
}
## ------------------------- MANIFEST & ECHO ------------------------------------
manif <- rbind(
  data.table(artifact="E1_Pathway_Summary",                  path=file.path(OUTT,"E1_Pathway_Summary.csv")),
  data.table(artifact="E2_Consistency_byPathway_MainM2",     path=file.path(OUTT,"E2_Consistency_byPathway_MainM2.csv")),
  data.table(artifact="E3_ModelStability_perMetabolite",     path=file.path(OUTT,"E3_ModelStability_perMetabolite.csv")),
  data.table(artifact="E3_ModelStability_byPathway",         path=file.path(OUTT,"E3_ModelStability_byPathway.csv")),
  data.table(artifact="E4_Fingerprint_Main_ctx",             path=file.path(OUTF,"E4_Fingerprint_Main_ctx.csv")),
  data.table(artifact="E5_LOQ_Impact_byPathway",             path=file.path(OUTT,"E5_LOQ_Impact_byPathway.csv")),
  data.table(artifact="Fig_E4_Fingerprint_png",              path=file.path(FIG,"E4_Fingerprint_Main_ctx.png")),   
  data.table(artifact="Fig_E5_LOQ_counts_png",               path=file.path(FIG,"E5_LOQ_Impact_byPathway_counts.png")), 
  data.table(artifact="Fig_E5_LOQ_rates_png",                path=file.path(FIG,"E5_LOQ_Impact_byPathway_rates.png")),  
  data.table(artifact="E6_Null_Fingerprint_Main_ctx (opt)",  path=file.path(OUTT,"E6_Null_Fingerprint_Main_ctx.csv")),
  data.table(artifact="Fig_I1_Interaction_Heatmap_M2",       path=file.path(FIG,"I1_Interaction_Heatmap_M2.png")),
  data.table(artifact="09_interaction_long",                 path=file.path(OUTT,"09_interaction_long.csv")),
  data.table(artifact="09_interaction_heatmap_matrix",       path=file.path(OUTT,"09_interaction_heatmap_matrix.csv")),
  data.table(artifact="09_interaction_strata_pred_effects",  path=file.path(OUTT,"09_interaction_strata_pred_effects.csv")),
  data.table(artifact="09_pathway_interaction_summary",      path=file.path(OUTT,"09_pathway_interaction_summary.csv"))
)

manif[, exists := file.exists(path)]
fwrite(manif, file.path(OUTD, "Step9_manifest.csv"))
manif[, `:=`(
  fdr_cutoff    = FDR_CUTOFF,
  main_model    = MAIN_MOD,
  main_exposure = MAIN_EXP,
  main_context  = paste(MAIN_CTX, collapse = ";")
)]
say("[Step9] completed. Artifacts written under results_exploratory/.")
print(manif) 

##### <<< END Step9.1.R <<< #####


##### >>> BEGIN Step10.R >>> #####

#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(data.table); library(tools); library(jsonlite) })

ROOT <- getwd()
INT  <- file.path(ROOT,"03_intermediate_data")
PROC <- file.path(ROOT,"04_processed_data")
RES5 <- file.path(ROOT,"05_results","aim2a_linear")
POST <- file.path(RES5,"results_postproc")
SENS <- file.path(RES5,"results_sensitivity")
EXPL <- file.path(RES5,"results_exploratory")   # 若无则跳过
FIGS <- file.path(ROOT,"05_results","figures")
REL  <- file.path(ROOT,"05_results","release")
AUXD <- file.path(ROOT,"02_data_dict")

dir.create(REL, FALSE, TRUE)
dir.create(FIGS, FALSE, TRUE) 
say <- function(...) cat(sprintf(...), "\n")
# Step9 探索性（若有）——递归扫描 CSV；并显式纳入 Step9 的图件目录
if (dir.exists(EXPL)) {
  step9_csvs <- list.files(EXPL, pattern="\\.csv$", full.names=TRUE, recursive=TRUE)
  step9_figs <- list.files(file.path(EXPL,"figures"), pattern="\\.(png|pdf)$",
                           full.names=TRUE, recursive=TRUE)
} else {
  step9_csvs <- character(0); step9_figs <- character(0)
}
# ---------------- 1) MANIFEST: 列出关键产物并计算 md5 ----------------
cands <- c(
  # Step1/2/3/4 关键中间件/字典
  file.path(INT, c("all_headers.rds","step1_file_summary.csv","diet_foodgroups_present.csv",
                   "nmr_biomarker_dictionary.csv","qc_codebook.csv",
                   "step3_nonmissing_summary.csv","step3_columns_used.csv")),
  # Step4 QC主产物（若存在）
  file.path(PROC, c("nmr_after_qc_final.rds","nmr_after_qc_strict.rds")),
  # Step5/6/7 主结果与派生
  file.path(RES5, "all_associations.csv"),
  file.path(POST, c("all_associations_annotated_fdr.csv",
                    "summary_counts_by_group.csv",
                    "summary_counts_by_category.csv",
                    "top_hits_by_group.csv")),
  # Step8 敏感性
  list.files(file.path(SENS,"tables"), pattern="\\.csv$", full.names=TRUE),
  list.files(file.path(SENS,"fig_data"), pattern="\\.csv$", full.names=TRUE),
  # Step9（修复：递归纳入 CSV 与 Step9 专属图件）
  step9_csvs,
  step9_figs,
  
  # 全局图件（若你仍需保留）
  if (dir.exists(FIGS)) list.files(FIGS, pattern="\\.(png|pdf)$", full.names=TRUE) else character(0)
)

if (!exists("step9_csvs")) step9_csvs <- character(0)
cands <- unique(Filter(file.exists, c(cands, step9_csvs)))
read_dims <- function(p){
  ext <- tolower(tools::file_ext(p))
  out <- list(nrow = NA_integer_, ncol = NA_integer_)
  try({
    if (ext %in% c("csv","tsv")) {
      dt <- data.table::fread(p, nrows = 100, showProgress = FALSE)
      out$ncol <- ncol(dt)
      if (requireNamespace("R.utils", quietly = TRUE)) {
        # 跨平台行计数（含表头）
        n_all <- R.utils::countLines(p)
        out$nrow <- max(n_all - 1L, 0L)
      } else {
        # 无硬依赖时不要调用系统命令，返回 NA 以保证可移植
        out$nrow <- NA_integer_
      }
    } else if (ext == "rds") {
      ob <- readRDS(p)
      if (is.data.frame(ob)) { out$nrow <- nrow(ob); out$ncol <- ncol(ob) }
    }
  }, silent = TRUE)
  out
}
man <- rbindlist(lapply(cands, function(p){
  info <- file.info(p)
  dims <- read_dims(p)
  data.table(
    artifact = basename(p),
    path = normalizePath(p, winslash="/", mustWork=FALSE),
    bytes = info$size, md5 = md5sum(p)[[1]],
    nrow = dims$nrow, ncol = dims$ncol
  )
}), fill=TRUE)

fwrite(man, file.path(REL,"manifest.csv"))
say("[MANIFEST] %d files listed.", nrow(man))

# ---------------- 2) CODEBOOK: 释义/模型口径/LOQ政策 ----------------
# 2.1 代谢物字典与单位（兼容列名）
dict_base <- file.path(INT,"nmr_biomarker_dictionary.csv")
anno_file <- file.path(AUXD,"metabolite_annotation.csv")  # 若无则跳过
codebook <- data.table()
if (file.exists(dict_base)) {
  db <- fread(dict_base); setDT(db); setnames(db, tolower(names(db)))
  # 标准化代谢物键值
  keycol <- if ("metabolite" %in% names(db)) "metabolite" else "field_id_num"
  if (keycol=="field_id_num" && !"metabolite" %in% names(db)) {
    db[, metabolite := sprintf("p%05d_i0", as.integer(field_id_num))]
  }
  keep <- intersect(c("metabolite","nmr_name_en","nmr_name_cn","unit_final","category_final"), names(db))
  codebook <- unique(db[, ..keep])
}
# 2.2 合并外部注释（如有）
if (file.exists(anno_file)) {
  an <- fread(anno_file, showProgress=FALSE); setDT(an); setnames(an, tolower(names(an)))
  if (!"field_id" %in% names(an)) an[, field_id := as.integer(sub("^p","", sub("_i\\d+$","", metabolite)))]
  if (!"unit" %in% names(an) && "unit_from_new_dict" %in% names(an)) setnames(an,"unit_from_new_dict","unit")
  an[, metabolite := ifelse("metabolite" %in% names(an), metabolite, sprintf("p%05d_i0", field_id))]
  codebook <- unique(merge(codebook, an[, .(metabolite, short_code, label_short, unit)], by="metabolite", all=TRUE))
}
# 2.3 模型与暴露/语境口径说明
model_defs <- data.table(
  model = c("M1","M2","M3","M4"),
  desc  = c("Base covariates","M1 + diet PCA (K=19)","M2 + SES (暂未启用)","M2 + PA/SB (交互/分层/完全个案上限≈34.7k)")
)
policy <- data.table(
  item=c("FDR","LOQ policy","Population"),
  detail=c("Benjamini–Hochberg within (context, exposure, model)",
           "行级掩蔽，≥40%列级剔除，20–40%标注谨慎；标准版247，严格版243",
           "S4 = WebQ≥2 ∩ NMR；审计提供各模型 n 上限与实际分布")
)
cb_out <- list(
  metabolite_dictionary = codebook,
  model_definitions = model_defs,
  analysis_policies = policy
)
writeLines(toJSON(cb_out, pretty=TRUE, auto_unbox=TRUE), file.path(REL,"codebook.json"))
say("[CODEBOOK] dictionary + model/policy written.")

# ---------------- 3) SESSION INFO ----------------
sink(file.path(REL,"sessionInfo.txt")); print(sessionInfo()); sink()
say("[SESSION] sessionInfo captured.")

# ---------------- 4) 读我（方法简表） ----------------
readme <- c(
  "# UKB Fibre × PA/SB — NMR MWAS Release",
  "",
  "## Contents",
  "- manifest.csv: all artifacts with absolute paths & md5",
  "- codebook.json: metabolite dictionary, model definitions, analysis policies",
  "- sessionInfo.txt: R environment",
  "",
  "## Notes",
  "- M3 (SES) currently disabled per plan; will be enabled when SES variables are added.",
  "- Sensitivity includes strict-LOQ filtering & non-refit FDR recomputation.",
  "- For detailed flow (S0→S4→M1–M4) see Step7 figure inputs."
)
readme <- c(readme,
            "- Note: If 'stages_summary.csv' is unavailable, Fig1 flow uses a placeholder edge set.")
writeLines(readme, file.path(REL,"README.md"))
say("[README] written.")

# 在 Step10 中、manifest 写完后插入：
library(data.table); library(ggplot2)

DIAG <- file.path(RES5, "diagnostics", "study_population_audit")

# ---- Fig1: CONSORT / Flow（健壮版）----
# ============ Fig1：Sankey 边表兜底生成（写出列名统一为 'n'） ============
DIAG    <- file.path(RES5, "diagnostics", "study_population_audit")
stagesf <- file.path(DIAG, "stages_summary.csv")
ubf     <- file.path(DIAG, "complete_case_upper_bounds_from_trace.csv")
nrf     <- file.path(DIAG, "model_nobs_realized_from_res.csv")

build_edges_safe <- function(){
  if (!file.exists(stagesf)) { message("[Fig1] stages_summary.csv not found; skip edges."); return(invisible(NULL)) }
  ST <- data.table::fread(stagesf, showProgress = FALSE)
  data.table::setDT(ST); data.table::setnames(ST, tolower(names(ST)))
  if ("stage_id" %in% names(ST)) ST[, stage_id := toupper(as.character(stage_id))]
  n_S4 <- ST[stage_id == "S4", as.integer(n)][1L]
  
  agg_edges <- function(DT, val_col, fun){
    data.table::setDT(DT); data.table::setnames(DT, tolower(names(DT)))
    if (!all(c("model", val_col) %in% names(DT))) return(NULL)
    out <- DT[, .(value = fun(get(val_col), na.rm = TRUE)),
              by = .(to = toupper(as.character(model)))]
    out[, `:=`(from = "S4", value = as.integer(round(value)))]
    unique(out[is.finite(value)], by = c("from","to"))
  }
  
  edges_M <- NULL
  if (file.exists(ubf)) edges_M <- agg_edges(data.table::fread(ubf, showProgress=FALSE), "n_upper", max)
  if (is.null(edges_M) || !nrow(edges_M)) {
    if (file.exists(nrf)) edges_M <- agg_edges(data.table::fread(nrf, showProgress=FALSE), "n_med", median)
  }
  if (is.null(edges_M) || !nrow(edges_M)) { message("[Fig1] no UB/NR; skip edges."); return(invisible(NULL)) }
  
  if (!is.finite(n_S4)) n_S4 <- max(edges_M$value, na.rm = TRUE)
  
  EDGES <- data.table::rbindlist(list(
    data.table::data.table(from = "S0", to = "S4", value = as.integer(n_S4)),
    edges_M[order(to)]
  ), use.names = TRUE, fill = TRUE)
  
  EDGES[, value := as.integer(round(value))]
  EDGES[value < 0L, value := 0L]
  if (is.finite(n_S4)) EDGES[to != "S4" & value > n_S4, value := n_S4]
  
  data.table::fwrite(EDGES, file.path(DIAG, "population_flow_edges.csv"))
  message("[Fig1] edges written with 'value' (dedup & aggregated).")
}
# —— 强制重建一次，覆盖旧版边表 —— 
build_edges_safe()

# (补充) 读取刚生成的文件以供 ggplot 使用
edgesf <- file.path(DIAG, "population_flow_edges.csv")
if (file.exists(edgesf)) {
  edges <- fread(edgesf)
  # 确保 ggplot 使用的列名为 'n'
  if ("value" %in% names(edges) && !"n" %in% names(edges)) setnames(edges, "value", "n")
} else {
  edges <- data.table(from="S_ERR", to="S_ERR", n=0) # 兜底
}

# 可视化（简明横向分段，y 映射为计数）
p <- ggplot(edges, aes(x = from, xend = to, y = n, yend = n)) +
  geom_segment(linewidth = 1) +
  labs(title = "CONSORT / Flow (S0→S4→M1–M4)", x = NULL, y = "Count") +
  theme_minimal(base_size = 11)

ggsave(file.path(FIGS, "Fig1_Consort_Flow.png"),
       p, width = 8, height = 4, dpi = 300)


S2J <- fread(file.path(RES5,"results_sensitivity","tables","S2_Jaccard_Main_byModel.csv"))
# 每个 model 画一个 3×3 矩阵热图（fibre_g / fibre_per_1000kcal / fibre_resid_z）
for (m in unique(S2J$model)) {
  d <- S2J[model==m]
  p <- ggplot(d, aes(exp_i, exp_j, fill=jaccard)) +
    geom_tile() + geom_text(aes(label=sprintf("%.2f", jaccard))) +
    scale_x_discrete(position="top") + labs(title=paste("Jaccard (main,",m,")"))
  fn <- file.path(FIGS, sprintf("Fig3_Jaccard_main_%s.png", m))
  ggsave(fn, p, width=5, height=4, dpi=300)
  
}
# UpSet 数据（S2_UpSet_long_main.csv）保留给投稿时做集合条图/UpSetR 专门图；此处不强制渲染。

S3 <- fread(file.path(RES5,"results_sensitivity","tables","S3_Power_Link_Significance.csv"))
p <- ggplot(S3, aes(n_med, n_sig, color=model)) +
  geom_point(alpha=.7) + labs(x="Realized n (median)", y="# significant (q<0.05)",
                              title="Link significance vs realized sample size")
ggsave(file.path(FIGS, "Fig5_Power_vs_Significance.png"),
       p, width=6, height=4, dpi=300)

# ---- E4 指纹（优先复用 Step9 图；否则“按Step9语义”重渲染）----
e4_fig <- file.path(RES5,"results_exploratory","figures","E4_Fingerprint_Main_ctx.png")
if (file.exists(e4_fig)) {
  say("[E4] figure found in Step9: %s", e4_fig)
  file.copy(e4_fig, file.path(FIGS, basename(e4_fig)), overwrite = TRUE)
} else {
  e4_candidates <- c(
    file.path(RES5,"results_exploratory","fig_data","E4_Fingerprint_Main_ctx.csv"),
    file.path(RES5,"results_exploratory","tables","E4_Fingerprint_Main_ctx.csv")
  )
  e4f <- e4_candidates[file.exists(e4_candidates)][1]
  if (!length(e4f)) {
    say("[E4] no CSV present — skip re-render.")
  } else {
    E4 <- data.table::fread(e4f); data.table::setnames(E4, tolower(names(E4)))
    ## [T10-E4] 兼容 k_sig / n_sig / k_signif 三种命名
    cand_k <- intersect(c("k_sig","n_sig","k_signif"), names(E4))
    if (!length(cand_k)) stop("[E4] CSV missing any of k_sig/n_sig/k_signif.")
    setnames(E4, cand_k[1], "k_sig")   # 统一为 k_sig
    req <- c("pathway","exposure","model","k_sig")
    if (!all(req %in% names(E4))) stop("[E4] CSV missing required columns: ",
                                       paste(setdiff(req, names(E4)), collapse=", "))
    # 路径按总显著数排序，严格复刻 Step9 语义
    ord <- E4[, .(tot = sum(k_sig, na.rm=TRUE)), by=.(pathway)][order(-tot, pathway)]$pathway
    E4[, pathway := factor(pathway, levels = ord)]
    
    p <- ggplot2::ggplot(E4, ggplot2::aes(x = exposure, y = forcats::fct_rev(pathway), fill = k_sig)) +
      ggplot2::geom_tile() +
      ggplot2::geom_text(ggplot2::aes(label = ifelse(is.finite(k_sig) & k_sig>0, k_sig, "")), size = 3) +
      ggplot2::facet_wrap(~model, nrow = 1) +
      ggplot2::scale_fill_gradient(low = "white", high = "black") +
      ggplot2::labs(x = NULL, y = NULL, fill = "Significant\n(k_sig)",
                    title = "Pathway fingerprint of significant metabolites",
                    subtitle = "Context = main; FDR < 0.05") +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(panel.grid = element_blank(),
                     strip.text = ggplot2::element_text(face = "bold"),
                     axis.text.y = ggplot2::element_text(size = 8))
    ggplot2::ggsave(file.path(FIGS, "Fig4_Fingerprint_main.png"),
                    p, width = 12, height = 0.25*length(ord) + 3, dpi = 300)
  }
}
# ---- E5 LOQ 影响（优先复用 Step9 图；否则兼容重渲染）----
e5_tbl  <- file.path(RES5,"results_exploratory","tables","E5_LOQ_Impact_byPathway.csv")
e5_figs <- c(file.path(RES5,"results_exploratory","figures","E5_LOQ_Impact_byPathway_counts.png"),
             file.path(RES5,"results_exploratory","figures","E5_LOQ_Impact_byPathway_rates.png"))

if (any(file.exists(e5_figs))) {
  say("[E5] figures found in Step9.")
  file.copy(e5_figs[file.exists(e5_figs)], FIGS, overwrite = TRUE)
} else if (!file.exists(e5_tbl)) {
  say("[E5] table not found — skip.")
} else {
  E5 <- tryCatch(fread(e5_tbl), error=function(e) NULL)
  if (is.null(E5) || nrow(E5)==0L) {
    say("[E5] empty or unreadable — skip re-render.")
  } else {
    setnames(E5, tolower(names(E5)))
    if (!"pathway" %in% names(E5)) {
      alt <- intersect(c("family","category","class"), names(E5))
      if (length(alt)) setnames(E5, alt[1], "pathway")
    }
    E5[, pathway := as.character(pathway)]
    if (!"delta_sig_after_strict" %in% names(E5) && all(c("n_lost","n_gain") %in% names(E5))) {
      E5[, delta_sig_after_strict := as.integer(n_gain) - as.integer(n_lost)]
    }
    nonzero <- any(abs(E5$delta_sig_after_strict) > 0, na.rm=TRUE)
    if (nonzero) {
      E5d <- E5[is.finite(delta_sig_after_strict)]
      if (nrow(E5d)) {
        E5d[, pw := forcats::fct_reorder(pathway, delta_sig_after_strict, .fun=median, .na_rm=TRUE)]
        p_delta <- ggplot(E5d, aes(pw, delta_sig_after_strict)) +
          geom_col() + coord_flip() +
          labs(x=NULL, y="Δ #Significant (strict LOQ – base)",
               title="LOQ impact by pathway (delta)") +
          theme_minimal(base_size = 11) + theme(panel.grid.major.y = element_blank())
        ggsave(file.path(FIGS, "Fig5b_LOQ_Impact_byPathway.png"),
               p_delta, width=7, height=8, dpi=300)
      } else say("[E5] delta all NA — skip delta plot.")
    } else if (all(c("n_lost","n_gain") %in% names(E5))) {
      E5l <- melt(E5, id.vars="pathway", measure.vars=c("n_lost","n_gain"),
                  variable.name="type", value.name="count")
      if (nrow(E5l)) {
        E5l[, pw := forcats::fct_reorder(pathway, count, .fun=sum, .na_rm=TRUE)]
        p_cnt <- ggplot(E5l, aes(count, forcats::fct_rev(pw), fill=type)) +
          geom_col() + labs(x="Count", y=NULL, fill=NULL,
                            title="LOQ impact by pathway (counts)") +
          theme_minimal(base_size = 11) + theme(panel.grid.major.y = element_blank())
        ggsave(file.path(FIGS, "Fig5b_LOQ_Impact_byPathway_counts.png"),
               p_cnt, width=10, height=0.25*length(unique(E5l$pathway))+3, dpi=300)
      }
      if ("n_in_pathway_main" %in% names(E5)) {
        E5r <- copy(E5)
        E5r[, `:=`(lost_rate = n_lost/pmax(n_in_pathway_main,1),
                   gain_rate = n_gain/pmax(n_in_pathway_main,1))]
        E5r <- melt(E5r, id.vars="pathway",
                    measure.vars=c("lost_rate","gain_rate"),
                    variable.name="type", value.name="rate")
        if (nrow(E5r)) {
          E5r[, pw := forcats::fct_reorder(pathway, rate, .fun=median, .na_rm=TRUE)]
          p_rate <- ggplot(E5r, aes(rate, forcats::fct_rev(pw), color=type)) +
            geom_point() + scales::scale_x_continuous(labels=scales::percent_format(accuracy=0.1)) +
            labs(x="Rate within pathway (main ctx)", y=NULL, color=NULL,
                 title="Relative LOQ impact by pathway") +
            theme_minimal(base_size = 11) + theme(panel.grid.major.y = element_blank())
          ggsave(file.path(FIGS, "Fig5c_LOQ_Impact_byPathway_rates.png"),
                 p_rate, width=10, height=0.25*length(unique(E5r$pathway))+3, dpi=300)
        }
      }
    } else say("[E5] neither delta nor counts available — skip.")
  }
}

# ---------------- 5) 打包 ----------------
tarfile <- file.path(dirname(REL), sprintf("UKB_Fibre_PA_MWAS_Release_%s.tar.gz",
                                           format(Sys.time(), "%Y%m%d")))
cmd <- sprintf("tar -C %s -czf %s .", shQuote(REL), shQuote(tarfile))
status <- system(cmd)
if (status != 0) warning(sprintf("[TAR] non-zero exit status: %s", status))
say("[TAR] created: %s", tarfile)

say("DONE. Release bundle is ready.") 

##### <<< END Step10.R <<< #####
