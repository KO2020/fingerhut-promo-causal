-- Load the raw export into a table: one row per event.
-- Run from the repo root so the relative path resolves.
-- Note: timestamps are stored as timestamptz (an absolute instant). All dates are
-- derived in UTC via epoch arithmetic, never cast(... as date), which would use the
-- session time zone (see "Conventions" in sql/README.md).
create or replace table events as
select * from read_csv_auto('Fingerhut Data/export.csv');
