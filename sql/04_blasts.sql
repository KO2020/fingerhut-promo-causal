-- One row per mass-blast we analyze. Add a row to analyze another blast.
-- burst_start/end: first/last promotion_created of the burst (explicit UTC, so the
-- result does not depend on the computer's time zone).
-- min_days/max_days: the days-since-approval window used as the analysis cohort.
create or replace table blasts as
-- 2022-02-01: the first "mass" blast (Jan 31 in US time; 487K accounts, 85% of eligible accounts).
-- Not randomized (activated accounts were never promoted); used only as an out-of-sample check of
-- the 12-17 outcome model (R/12). Same 17-81 day window as 12-17 for comparability.
select * from (values
  ('2021-12-17', timestamptz '2021-12-18 00:25:10.390+00', timestamptz '2021-12-18 00:32:58.300+00', 17.0, 81.0),
  ('2022-02-01', timestamptz '2022-02-01 07:03:07.857+00', timestamptz '2022-02-01 07:26:59.486+00', 17.0, 81.0)
) as t(blast_id, burst_start, burst_end, min_days, max_days);
