-- One row per approved account with the timestamps needed to know its state on any date.
-- Depends on: events
create or replace table acct_state as
select account_id,
       min(case when event_name in ('application_web_approved','application_phone_approved')
                then event_timestamp end)                                          as t_appr,
       case when min(case when event_name = 'application_phone_approved' then event_timestamp end)
                 is not null
             and min(case when event_name = 'application_web_approved' then event_timestamp end)
                 is null
            then 'phone' else 'web' end                                            as appr_channel,
       min(case when event_name in ('place_order_web','place_order_phone')
                then event_timestamp end)                                          as t_order,
       min(case when event_name = 'order_shipped' then event_timestamp end)        as t_ship,
       min(case when event_name = 'promotion_created' then event_timestamp end)    as t_promo1
from events
group by account_id
having t_appr is not null;
