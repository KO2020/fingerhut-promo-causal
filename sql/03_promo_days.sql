-- Which accounts got a promo on which day (counts days, not rows: several rows can share a send).
-- Depends on: events
create or replace table promo_days as
select distinct account_id, cast(event_timestamp as date) as promo_day
from events
where event_name = 'promotion_created';
