# The short version, for a non-technical reader

## What was asked

Drug companies pay doctors: meals, speaker fees, consulting, travel. Every one of
these payments is public in the federal Open Payments database. Medicare also
publishes how often each doctor prescribes each drug. Put the two together and a
natural question follows: when a company pays a doctor in connection with a drug,
does that doctor then prescribe more of it?

This project answers that for diabetes drugs (including the newer GLP-1 drugs such
as Ozempic and Mounjaro) from 2019 to 2024, and checks the answer on blood
thinners.

## Why the obvious comparison is wrong

The simple approach compares doctors who were paid with doctors who were not. Paid
doctors prescribe the drug far more, and it is tempting to call the gap the effect
of the payment.

It is not. Sales representatives do not pick doctors at random. They visit the
doctors who already prescribe their drug the most. So paid doctors were heavy
prescribers before any money changed hands. The simple comparison mixes up "who
gets paid" with "what payment does".

The fix used here is to compare each doctor with themselves: the same doctor, the
same drug, before and after a payment, while also allowing for everything else
that changed for that doctor that year and for that drug that year. A built in
check confirms the fix: a payment next year cannot cause prescribing this year, so
any apparent "effect" of next year's payment is a measure of leftover bias.

## What was found

- **Payments do raise prescribing, but only a little.** A payment relationship
  about a drug goes with about 2.5% to 4% more Medicare prescriptions of it.
- **Most of the obvious gap is targeting.** The simple comparison says +23.6%.
  About five sixths of that disappears once each doctor is compared with
  themselves. For blood thinners the gap shrinks from +43.4% to +1.9%.
- **The size of the effect has not changed much in a decade.** Earlier studies,
  using data from 2013 to 2015, found effects of a similar size. The GLP-1 drugs
  respond a little more (+4.7%), an older class of diabetes drugs not at all.
- **In money terms, the return is small.** A common industry and press
  calculation divides a paid doctor's Medicare spending on a drug by the payments,
  and gets about $161 per payment dollar. Almost all of that spending would have
  happened anyway. The part caused by the payment is about $3.54 to $5.76 per
  payment dollar, before manufacturer rebates and for Medicare only.

## What it does not mean

- **It does not prove any individual doctor was influenced.** These are averages
  across tens of thousands of doctors.
- **It is not proof of cause and effect.** The checks pass for how much doctors
  prescribe, but a small amount of targeting probably remains. Whether a doctor
  starts prescribing a drug at all is harder: doctors who were already starting
  to prescribe were the ones being paid, so that result rests on an extra
  assumption.
- **It covers Medicare only.** GLP-1 drugs are also widely used through private
  insurance and cash payment, which these data do not see.
- **It says nothing about whether the extra prescriptions were good or bad for
  patients.** The data record prescriptions, not health outcomes.
- **For blood thinners the evidence is weaker.** The small association is there,
  but prescribing does not rise after a doctor's first payment the way it does for
  diabetes drugs.

## Why trust the method

Before touching real data, every method was tested on made up data where the true
effect was known in advance. The simple comparison was wrong by a factor of more
than ten when representatives targeted doctors who already favoured a drug. The
method used here got the right answer in that case. One kind of targeting (on a
doctor whose use of one particular drug is already rising) fools every method
tried; the project tests for it rather than assuming it away.

All data are public, every input file is fingerprinted, and an automated test
fails if any number in the write ups drifts from the results files.

The technical details are in [results.md](results.md) and the
[README](../README.md).
