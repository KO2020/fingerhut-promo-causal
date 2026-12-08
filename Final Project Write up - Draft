---
title: "STAT 420 - Final Project - Draft"
format: html
jupyter: python3
---

Potential Questions:

1. Does offering a promo raise the chance order ships?
2. Which segment is most likely to benefit from an uplift in success rate from getting a promo?

Sections

i. Describe the data clearly - where does the data come from? which variables are included in the analysis?
ii. what is the causal query of interest?
iii. What is the assumed SCM - DAG
iv. What are the identification, estimation, and sensitivity analysis techniques used and why?
v. what are the results and conclusions, limitations

Some exploratory questions:
1. Can I back into how the promos were assigned before the intervention?
2. Average number of journey steps?
3. Are these existing users or net new?

Data Exploration:

Data set spans from Jan 2021 to Sept 2023. Each journey ends when an order is shipped. Not all placed orders ship


Where the intervention starts: promos
  jump from about 700–1,200 accounts a day
  to mass blasts: 487K accounts on
  2022-01-31, then 315K on 02-11, 180K on
  03-01 and 184K on 03-08.

  A promo is typically sent after an account is approved and only if there is not prior order placed. BUT the same account can receive multiple promos thourghout its lifetime, in fact the average number of promos an account receives is 4 (4 sep promo days).

  Considerations for IPCW, have thought about time gating the success window to establish and apples to apples view of the customer groups
Confounders:
- Journey stage- promos went only to accounts that were approved but hadn't ordered (adjsut by only including accounts that haven't ordered before promo)
- Time since approval - each promo blast targeted a window of approval dates (maybe we pick on of the blasts to start with )
- Prior promos - accounts that had a promo before were more liely to be picked

Unobserved
- Credit limit, risk score, demographics. 

