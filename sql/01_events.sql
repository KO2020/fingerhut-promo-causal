-- Load the raw export into a table: one row per event.
-- Run from the repo root so the relative path resolves.
-- Note: timestamps are stored as timestamptz (an absolute instant). Casting to a date
-- uses the session time zone, so agree on one (e.g. SET TimeZone = 'UTC') before
-- building promo_days; Katya's original notebook ran in Pacific time.
create or replace table events as
select * from read_csv_auto('Fingerhut Data/export.csv');
