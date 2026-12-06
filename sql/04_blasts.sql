-- One row per mass-blast we analyze. Add a row to analyze another blast.
-- burst_start/end: first/last promotion_created of the burst (explicit UTC, so the
-- result does not depend on the computer's time zone).
-- min_days/max_days: the days-since-approval window used as the analysis cohort.
create or replace table blasts as
select * from (values
  ('2021-12-17', timestamptz '2021-12-18 00:25:10.390+00', timestamptz '2021-12-18 00:32:58.300+00', 17.0, 81.0)
) as t(blast_id, burst_start, burst_end, min_days, max_days);
