-- Pre-burst features for the analysis cohort (in_window accounts), one row per account x blast.
-- Everything is measured STRICTLY BEFORE burst_start, so these are pre-treatment variables.
-- Depends on: events, blasts, blast_cohort (run 01-05 first).
-- Uses epoch() arithmetic only (no time-zone functions), so it also runs in R's duckdb
-- without the ICU extension. "Days" below are UTC days.
-- Counts are of event ROWS (the raw export contains repeated identical rows), so a count
-- is "number of logged events", not "number of distinct moments".
create or replace table blast_features as
with c as (
  select bc.blast_id, bc.account_id, bc.appr_channel, bc.had_prior_promo,
         bc.days_since_appr, bc.treated, b.burst_start
  from blast_cohort bc
  join blasts b on b.blast_id = bc.blast_id
  where bc.in_window
),
pre as (
  select c.blast_id, c.account_id,
    -- promotion history
    count(*) filter (where e.event_name = 'promotion_created')                              as n_prior_promo_rows,
    count(distinct case when e.event_name = 'promotion_created'
                        then floor(epoch(e.event_timestamp) / 86400) end)                   as n_promo_days,
    -- recency, in days before burst_start (NULL = never happened)
    (epoch(max(c.burst_start)) - epoch(max(e.event_timestamp)))                  / 86400.0  as d_last_event_any,
    (epoch(max(c.burst_start)) - epoch(max(e.event_timestamp) filter (where e.event_name <> 'promotion_created'))) / 86400.0 as d_last_event_nonpromo,
    -- customer recency: days since the last event that is NOT a promo or a catalog mailing (Fingerhut's own actions)
    (epoch(max(c.burst_start)) - epoch(max(e.event_timestamp) filter (where e.event_name not in ('promotion_created','catalog_(mail)','catalog_(email)_(experian)')))) / 86400.0 as d_last_event_customer,
    (epoch(max(c.burst_start)) - epoch(max(e.event_timestamp) filter (where e.event_name = 'promotion_created')))  / 86400.0 as d_last_promo,
    (epoch(max(c.burst_start)) - epoch(max(e.event_timestamp) filter (where e.event_name = 'browse_products')))    / 86400.0 as d_last_browse,
    (epoch(max(c.burst_start)) - epoch(max(e.event_timestamp) filter (where e.event_name in ('campaignemail_clicked','campaign_click')))) / 86400.0 as d_last_click,
    -- engagement and application history (counts of logged events)
    count(*) filter (where e.event_name = 'browse_products')                   as n_browse_products,
    count(*) filter (where e.event_name = 'view_cart')                         as n_view_cart,
    count(*) filter (where e.event_name = 'add_to_cart')                       as n_add_to_cart,
    count(*) filter (where e.event_name = 'begin_checkout')                    as n_begin_checkout,
    count(*) filter (where e.event_name = 'application_web_view')              as n_application_web_view,
    count(*) filter (where e.event_name = 'application_web_submit')            as n_application_web_submit,
    count(*) filter (where e.event_name = 'campaign_click')                    as n_campaign_click,
    count(*) filter (where e.event_name = 'campaignemail_clicked')             as n_campaignemail_clicked,
    count(*) filter (where e.event_name = 'catalog_(mail)')                    as n_catalog_mail,
    count(*) filter (where e.event_name = 'catalog_(email)_(experian)')        as n_catalog_email,
    count(*) filter (where e.event_name = 'customer_requested_catalog_(digital)') as n_catalog_requested,
    count(*) filter (where e.event_name = 'account_activitation')              as n_account_activation,
    count(*) filter (where e.event_name = 'fingerhut_university')              as n_fingerhut_university,
    count(*) filter (where e.event_name = 'site_registration')                 as n_site_registration,
    -- prior decline and 3rd-party pre-application (DAG candidates)
    count(*) filter (where e.event_name in ('application_web_declined','application_phone_declined')) as n_prior_declines,
    count(*) filter (where e.event_name = 'pre-application_(3rd_party_affiliates)')                   as n_preapp_3rd_party
  from c
  join events e
    on e.account_id = c.account_id
   and e.event_timestamp < c.burst_start
  group by c.blast_id, c.account_id
)
select c.blast_id, c.account_id, c.treated, c.appr_channel, c.had_prior_promo, c.days_since_appr,
       coalesce(pre.n_prior_promo_rows, 0) as n_prior_promo_rows,
       coalesce(pre.n_promo_days, 0)       as n_promo_days,
       pre.d_last_event_any, pre.d_last_event_nonpromo, pre.d_last_event_customer, pre.d_last_promo, pre.d_last_browse, pre.d_last_click,
       coalesce(pre.n_browse_products, 0) as n_browse_products, coalesce(pre.n_view_cart, 0) as n_view_cart,
       coalesce(pre.n_add_to_cart, 0) as n_add_to_cart, coalesce(pre.n_begin_checkout, 0) as n_begin_checkout,
       coalesce(pre.n_application_web_view, 0) as n_application_web_view,
       coalesce(pre.n_application_web_submit, 0) as n_application_web_submit,
       coalesce(pre.n_campaign_click, 0) as n_campaign_click,
       coalesce(pre.n_campaignemail_clicked, 0) as n_campaignemail_clicked,
       coalesce(pre.n_catalog_mail, 0) as n_catalog_mail, coalesce(pre.n_catalog_email, 0) as n_catalog_email,
       coalesce(pre.n_catalog_requested, 0) as n_catalog_requested,
       coalesce(pre.n_account_activation, 0) as n_account_activation,
       coalesce(pre.n_fingerhut_university, 0) as n_fingerhut_university,
       coalesce(pre.n_site_registration, 0) as n_site_registration,
       coalesce(pre.n_prior_declines, 0) as n_prior_declines,
       coalesce(pre.n_preapp_3rd_party, 0) as n_preapp_3rd_party
from c
left join pre on pre.blast_id = c.blast_id and pre.account_id = c.account_id;
