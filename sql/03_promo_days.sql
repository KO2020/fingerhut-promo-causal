-- Which accounts got a promo on which day (counts days, not rows: several rows can share a send).
-- Days are UTC days, computed from epoch seconds (see "Conventions" in sql/README.md).
-- Depends on: events
create or replace table promo_days as
select distinct account_id,
       date '1970-01-01' + cast(floor(epoch(event_timestamp) / 86400) as integer) as promo_day
from events
where event_name = 'promotion_created';
