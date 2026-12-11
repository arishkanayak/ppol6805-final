# =====================================================================
# Tapped Out? Water Infrastructure and Female Employment in Kenya
#
# Hypothesis (second-order): female employment is spatially clustered across
# Kenya, and DHS clusters with long water-collection times sit in areas of
# low female employment, beyond what the broad north-south gradient
# (first-order trend) would produce.
#
# idhs_00001 = employment + water variables
# idhs_00002 = county (GEO_KE2022) + displaced GPS (GPSLAT/GPSLONG)
# =====================================================================


# ---- 0. Packages ---------------------------------------------------
library(tidyverse)
library(haven)
library(ipumsr)
library(sf)
library(janitor)
library(geodata)
library(spdep)
library(spatstat.geom)
library(spatstat.explore)
library(spatstat.random)

set.seed(2026)


# ---- 1. Folders ----------------------------------------------------
raw_dir   <- "raw"
clean_dir <- "data"

dir.create(clean_dir, showWarnings = FALSE, recursive = TRUE)

find_file <- function(pattern) {
  f <- list.files(raw_dir, pattern = pattern, recursive = TRUE,
                  full.names = TRUE, ignore.case = TRUE)
  if (length(f) == 0) stop("No file in raw_dir matches: ", pattern)
  f[1]
}

kenya_crs <- 21037  # Arc 1960 / UTM zone 37S, metres


# ---- 2. Read and merge the two extracts ----------------------------
d1 <- read_ipums_micro(read_ipums_ddi(find_file("idhs_00001\\.xml$")), verbose = FALSE)
d2 <- read_ipums_micro(read_ipums_ddi(find_file("idhs_00002\\.xml$")), verbose = FALSE) %>%
  select(IDHSPID, GEO_KE2022, GPSLAT, GPSLONG)

dhs <- d1 %>% left_join(d2, by = "IDHSPID")
stopifnot(nrow(dhs) == nrow(d1))
cat("Mean weight:", mean(dhs$PERWEIGHT), "\n")


# ---- 3. Recode -----------------------------------------------------
#   CURRWORK      0 = No, 10/11/12 = Yes, 98 = Missing, 99 = NIU
#   WKWORKLASTYR  0 = No, 11 = past year, 12 = currently, 13 = on leave
#   WKEARNTYPE    0 = Not paid, 1 = Cash only, 2 = Cash + in kind,
#                 3 = In kind only, 4 = Other, 9 = NIU
#   TIMETOWTRHH   minutes, 995 = On premises, 996-999 = missing codes
#   URBAN         1 = Urban, 2 = Rural

dhs <- dhs %>%
  mutate(county_name = as.character(as_factor(GEO_KE2022))) %>%
  mutate(across(c(CURRWORK, WKWORKLASTYR, WKEARNTYPE, TIMETOWTRHH,
                  URBAN, GEO_KE2022, PERWEIGHT),
                ~ as.numeric(zap_labels(.x))))

women <- dhs %>%
  mutate(
    weight      = PERWEIGHT,
    county_code = GEO_KE2022,
    urban       = as.numeric(URBAN == 1),
    
    working_now = case_when(CURRWORK == 0       ~ 0,
                            CURRWORK %in% 10:12 ~ 1,
                            TRUE                ~ NA_real_),
    
    paid_cash   = case_when(WKEARNTYPE %in% c(1, 2) ~ 1,
                            WKEARNTYPE %in% c(0, 3) ~ 0,
                            WKWORKLASTYR == 0       ~ 0,
                            TRUE                    ~ NA_real_),
    
    paid_cash_workers = case_when(WKEARNTYPE %in% c(1, 2) ~ 1,
                                  WKEARNTYPE %in% c(0, 3) ~ 0,
                                  TRUE                    ~ NA_real_),
    
    wealth      = as_factor(WEALTHQ),
    education   = as_factor(EDUCLVL)
  )

women %>%
  summarise(n_women      = n(),
            emp_rate     = weighted.mean(working_now, weight, na.rm = TRUE),
            paid_rate    = weighted.mean(paid_cash, weight, na.rm = TRUE),
            paid_workers = weighted.mean(paid_cash_workers, weight, na.rm = TRUE),
            missing_paid = mean(is.na(paid_cash))) %>%
  print()

women %>% count(WKWORKLASTYR, WKEARNTYPE) %>% print(n = 30)

# One row per household; the woman's weight stands in for the household weight
households <- dhs %>%
  distinct(IDHSHID, .keep_all = TRUE) %>%
  mutate(
    weight        = PERWEIGHT,
    county_code   = GEO_KE2022,
    on_premises   = case_when(TIMETOWTRHH == 995 ~ 1,
                              TIMETOWTRHH >= 996 ~ NA_real_,
                              TRUE               ~ 0),
    water_minutes = case_when(TIMETOWTRHH == 995 ~ 0,
                              TIMETOWTRHH >= 996 ~ NA_real_,
                              TRUE               ~ TIMETOWTRHH),
    over_30_min   = as.numeric(water_minutes > 30)
  )

households %>%
  summarise(n_households  = n(),
            on_premises   = mean(on_premises, na.rm = TRUE),
            mean_minutes  = mean(water_minutes, na.rm = TRUE),
            mean_min_away = mean(water_minutes[on_premises == 0], na.rm = TRUE),
            over_30       = mean(over_30_min, na.rm = TRUE)) %>%
  print()


# ---- 4. Cluster level (points) -------------------------------------
cluster_women <- women %>%
  group_by(dhsid = DHSID) %>%
  summarise(n_women   = n(),
            emp_rate  = weighted.mean(working_now, weight, na.rm = TRUE),
            paid_rate = weighted.mean(paid_cash, weight, na.rm = TRUE),
            .groups = "drop")

cluster_water <- households %>%
  group_by(dhsid = DHSID) %>%
  summarise(n_households      = n(),
            mean_water_min    = mean(water_minutes, na.rm = TRUE),
            share_on_premises = mean(on_premises, na.rm = TRUE),
            share_over_30     = mean(over_30_min, na.rm = TRUE),
            .groups = "drop")

clusters <- dhs %>%
  distinct(dhsid = DHSID, GPSLAT, GPSLONG, URBAN, county_code = GEO_KE2022, county_name) %>%
  filter(!is.na(GPSLAT), !is.na(GPSLONG),
         !(GPSLAT == 0 & GPSLONG == 0)) %>%
  mutate(urban = as.numeric(URBAN == 1)) %>%
  select(-URBAN) %>%
  left_join(cluster_women, by = "dhsid") %>%
  left_join(cluster_water, by = "dhsid") %>%
  st_as_sf(coords = c("GPSLONG", "GPSLAT"), crs = 4326) %>%
  st_transform(kenya_crs)

stopifnot(!anyDuplicated(clusters$dhsid))
cat("Clusters on the map:", nrow(clusters), "\n")


# ---- 5. County level (polygons) ------------------------------------
county_women <- women %>%
  group_by(county_code, county_name) %>%
  summarise(emp_rate  = weighted.mean(working_now, weight, na.rm = TRUE),
            paid_rate = weighted.mean(paid_cash, weight, na.rm = TRUE),
            .groups = "drop")

county_water <- households %>%
  group_by(county_code) %>%
  summarise(mean_water_min    = weighted.mean(water_minutes, weight, na.rm = TRUE),
            share_on_premises = weighted.mean(on_premises, weight, na.rm = TRUE),
            share_over_30     = weighted.mean(over_30_min, weight, na.rm = TRUE),
            .groups = "drop")

name_key <- function(x) str_to_lower(str_remove_all(x, "[^A-Za-z]"))

counties <- gadm("KEN", level = 1, path = raw_dir) %>%
  st_as_sf() %>%
  st_transform(kenya_crs) %>%
  mutate(key = name_key(NAME_1))

county_stats <- county_women %>%
  left_join(county_water, by = "county_code") %>%
  mutate(key = name_key(county_name))

anti_join(county_stats, st_drop_geometry(counties), by = "key") %>% print()

counties <- counties %>%
  left_join(county_stats, by = "key") %>%
  select(county_code, county_name, emp_rate, paid_rate,
         mean_water_min, share_on_premises, share_over_30)

stopifnot(nrow(counties) == 47, !anyNA(counties$emp_rate))

kenya <- st_union(counties) %>% st_as_sf()


# ---- 6. WPdx water points ------------------------------------------
wpdx_raw <- read_csv(find_file("wpdx.*\\.csv$"), show_col_types = FALSE) %>%
  rename_with(~ str_remove(.x, "^#")) %>%
  clean_names()

needed <- c("lat_deg", "lon_deg", "status_id", "source", "clean_adm1")
if (!all(needed %in% names(wpdx_raw))) {
  print(names(wpdx_raw))
  stop("Missing WPdx columns: ", paste(setdiff(needed, names(wpdx_raw)), collapse = ", "))
}

water_points <- wpdx_raw %>%
  filter(!is.na(lat_deg), !is.na(lon_deg)) %>%
  distinct(lat_deg, lon_deg, .keep_all = TRUE) %>%
  mutate(functional = status_id == "Yes") %>%
  select(source, clean_adm1, report_date, water_source_clean, status_id, functional,
         lat_deg, lon_deg) %>%
  st_as_sf(coords = c("lon_deg", "lat_deg"), crs = 4326) %>%
  st_transform(kenya_crs)

water_points <- water_points[kenya, ]

water_points %>% st_drop_geometry() %>% count(functional) %>% print()
water_points %>% st_drop_geometry() %>% count(source, sort = TRUE) %>% print(n = 10)

county_wp <- water_points %>%
  filter(functional) %>%
  st_join(counties["county_code"]) %>%
  st_drop_geometry() %>%
  group_by(county_code) %>%
  summarise(n_water_points = n(),
            n_wp_no_ea     = sum(source != "Evidence Action"),
            .groups = "drop")

counties <- counties %>%
  left_join(county_wp, by = "county_code") %>%
  mutate(across(c(n_water_points, n_wp_no_ea), ~ replace_na(.x, 0)))

counties %>% st_drop_geometry() %>%
  as_tibble() %>%
  select(county_name, n_water_points, n_wp_no_ea) %>%
  arrange(n_water_points) %>%
  print(n = 47)

st_write(clusters,     file.path(clean_dir, "clusters.gpkg"),     delete_dsn = TRUE, quiet = TRUE)
st_write(counties,     file.path(clean_dir, "counties.gpkg"),     delete_dsn = TRUE, quiet = TRUE)
st_write(kenya,        file.path(clean_dir, "kenya.gpkg"),        delete_dsn = TRUE, quiet = TRUE)
st_write(water_points, file.path(clean_dir, "water_points.gpkg"), delete_dsn = TRUE, quiet = TRUE)
write_rds(women,      file.path(clean_dir, "women.rds"))
write_rds(households, file.path(clean_dir, "households.rds"))


# ---- 7. Maps -------------------------------------------------------
map_points <- ggplot() +
  geom_sf(data = counties, fill = "grey95", colour = "grey70", linewidth = 0.2) +
  geom_sf(data = filter(water_points, functional),
          colour = "steelblue", size = 0.1, alpha = 0.3) +
  geom_sf(data = clusters, aes(colour = emp_rate), size = 0.8) +
  scale_colour_viridis_c(name = "Share of women\ncurrently working") +
  labs(title = "Functional water points (blue) and DHS clusters",
       caption = "Blue density reflects where organisations reported, not where water exists") +
  theme_void()

map_emp <- ggplot(counties) +
  geom_sf(aes(fill = emp_rate), colour = "white", linewidth = 0.2) +
  scale_fill_viridis_c(name = "Share of women\ncurrently working") +
  labs(title = "Female employment by county") +
  theme_void()

map_water <- ggplot(counties) +
  geom_sf(aes(fill = mean_water_min), colour = "white", linewidth = 0.2) +
  scale_fill_viridis_c(name = "Mean minutes\nto water", option = "magma", direction = -1) +
  labs(title = "Time to water source by county") +
  theme_void()

print(map_points)
print(map_emp)
print(map_water)
ggsave(file.path(clean_dir, "map_points.png"), map_points, width = 7, height = 8, dpi = 200)
ggsave(file.path(clean_dir, "map_emp.png"),    map_emp,    width = 7, height = 8, dpi = 200)
ggsave(file.path(clean_dir, "map_water.png"),  map_water,  width = 7, height = 8, dpi = 200)