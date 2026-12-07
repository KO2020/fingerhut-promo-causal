-- One row per account x blast for every account ELIGIBLE at burst_start:
-- approved before it, no order yet, not shipped yet.
-- Includes accounts outside the chosen days-since-approval window (in_window = false)
-- so plots and robustness checks can use them; the main analysis uses in_window.
-- treated = got a promotion_created inside [burst_start, burst_end].
create or replace table blast_cohort as
with burst_promos as (
  select distinct b.blast_id, e.account_id
  from blasts b
  join events e
    on e.event_name = 'promotion_created'
   and e.event_timestamp between b.burst_start and b.burst_end
)
select b.blast_id,
       a.account_id,
       a.appr_channel,
       coalesce(a.t_promo1 < b.burst_start, false) as had_prior_promo,
       date_diff('second', a.t_appr, b.burst_start) / 86400.0 as days_since_appr,
       (p.account_id is not null) as treated,
       (date_diff('second', a.t_appr, b.burst_start) / 86400.0 between b.min_days and b.max_days) as in_window
from blasts b
join acct_state a
  on a.t_appr < b.burst_start
 and (a.t_order is null or a.t_order >= b.burst_start)
 and (a.t_ship  is null or a.t_ship  >= b.burst_start)
left join burst_promos p
  on p.blast_id = b.blast_id and p.account_id = a.account_id;
