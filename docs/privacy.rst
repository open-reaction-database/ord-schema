:orphan:

##############
Privacy notice
##############

.. warning::

   **DRAFT — not adopted, not in force.** The natural-language search records
   nothing described here until this notice, or something it becomes, is
   published alongside it.

.. admonition:: Open before adoption

   - Name the people responsible, and who administers the project's cloud and
     Auth0 accounts; check the legal bases under `Your rights`_.
   - Decide the placeholders under `The natural-language search`_ and `The
     editor`_.
   - Write the search's records only to the store described here: the viewer's
     ``ORD_VIEWER_ASK_LOG=stdout`` must be off.
   - Build the session identifier and the feedback as described, or drop them.
   - Make each month's redacted copy once and never rewrite it, and delete
     copies taken out for analysis when the analysis is done.
   - Confirm the editor's sign-in options, and how long Auth0 keeps sign-in
     records.
   - Decide how we answer a request to remove someone's details from a published
     dataset.
   - Name the safeguards for transfers other than Anthropic's.
   - Decide what to do with the earlier site's Google Analytics data.

This notice covers the Open Reaction Database website: the viewer at
open-reaction-database.org, where anyone can browse and search the database,
and the editor at editor.open-reaction-database.org, where you sign in to
prepare datasets. The project is not a legal entity; the site is run by its
maintainers, *(names to be filled in)* ("we"). You can reach us at
help@open-reaction-database.org.

**********
The viewer
**********

The viewer has no accounts, sets no cookies, and runs no analytics or
advertising tag.

The web server logs each request: your IP address, your browser, the page you
opened, and the page you came from, but not the question or search you typed.
The log is deleted after **90 days**. We use it to keep the site running and to
count visits as totals, never by IP address.

Reactions you select are kept in your browser's session storage until you close
the tab. When a search names a compound, our server looks the name up with
public chemical name services (see `Services we use`_).

***************************
The natural-language search
***************************

You can describe the reactions you want in plain English; we translate that
into a structured query and run it. Unlike other searches, each query is
recorded, because the translation improves only by seeing where it went wrong.

What we keep
============

Your query and any structure you add; the structured query it became, with any
failed attempts and errors; how it ended; what it cost; which versions were in
use; a session identifier; and any feedback you leave. These records hold no
account, IP address, or cookie, and no name or email address unless you type
one.

The session identifier is random and lives only while the page is open; it is
not stored in your browser. It lets us read the queries from one visit together
— a rephrasing is the most useful part of the record — but not link two visits.

Who else sees it
================

Your query goes to Anthropic, whose model translates it and writes the summary
you read. A structure you draw or paste is not sent. Compound names in the
translation are looked up with public chemical name services; the model can
mistake other words for a compound name, so any part of your query may be
looked up.

**Please do not type anything you would not want recorded, read by us, or sent
to these services**, such as a colleague's name, an unpublished program, or a
compound you are not ready to disclose. We do not filter what you type.

What it is for
==============

- **Running and fixing the search.**
- **Improving it.** Badly translated queries become test cases. Test cases are
  public, so we write them ourselves rather than copy your query.
- **Research** on how people search a chemistry database in plain English. We
  publish only summaries and aggregates, never an individual query or visit.

We do not release the queries themselves.

How long we keep it
===================

Your query, the summary we wrote, and any comment you left are deleted after
**one year**. A redacted copy without them is kept for analysis and deleted
within **six years** of your query. *(To be decided: whether the redacted copy
also drops the model's explanations and error messages, which can quote your
query.)* It still holds the structured query, which can name the compounds,
people, or other terms you asked about.

The records are kept in a private store that only the maintainers who
administer the project's cloud account can read, and every read from it is
logged.

**********
The editor
**********

Your account
============

You sign in through Auth0, with an email address and password or with your
Google, GitHub, or ORCID account. We keep an account identifier, your GitHub
username or ORCID iD, and the name, email address, and picture your account
shares. Members of a group you join can see these details, and any dataset you
share with the group.

The editor keeps you signed in with a cookie and your browser's storage, for up
to 30 days. It runs no analytics or advertising tag. Its logs record what was
requested but not your IP address; they are deleted after **90 days**, and we
count them as totals too. When you look up a compound by name, our server sends
the name to public chemical name services.

Your details in your reactions
==============================

Each reaction you start from scratch records you, with these details, as its
experimenter and creator. A reaction can be submitted only if it names its
creator with an email address; you can change the rest before you submit.

You submit by opening a pull request on the public `ord-data
<https://github.com/open-reaction-database/ord-data>`__ repository on GitHub,
so the dataset and these details are public from then on and stay in its
history. An accepted dataset is published under `CC BY-SA 4.0
<https://creativecommons.org/licenses/by-sa/4.0/>`__, shown in the viewer, and
copied to our mirror on Hugging Face.

How long the editor keeps it
============================

We keep your account and your work until you ask us to delete them, which we do
within *(to be decided: how many days)*; backups are deleted 30 days after
that.

***************
Services we use
***************

- **Amazon Web Services** hosts the site and stores our records, in the United
  States.
- **Anthropic** translates natural-language queries, under its `Commercial
  Terms <https://www.anthropic.com/legal/commercial-terms>`__ and `Data
  Processing Addendum <https://www.anthropic.com/legal/data-processing-addendum>`__,
  which do not allow it to train on them.
- **Auth0** handles editor sign-in, under `Okta's privacy policy
  <https://www.okta.com/privacy-policy/>`__, with Google, GitHub, or ORCID if
  you sign in with one of them.
- `PubChem <https://pubchem.ncbi.nlm.nih.gov>`__, the `NCI/CADD Chemical
  Identifier Resolver <https://cactus.nci.nih.gov/chemical/structure>`__,
  `OPSIN <https://www.ebi.ac.uk/opsin/>`__, and, from the editor, `eMolecules
  <https://www.emolecules.com>`__ receive compound names to look up.
- **GitHub** hosts submissions and code, under its `privacy statement
  <https://docs.github.com/en/site-policy/privacy-policies/github-general-privacy-statement>`__,
  and **Hugging Face** hosts a mirror of the published data.
- **Read the Docs** hosts the documentation, under its `privacy policy
  <https://about.readthedocs.com/privacy-policy/>`__.

The viewer's pages load nothing from other services. The editor's pages contact
Auth0 and the service you sign in with, and load profile pictures from wherever
that service keeps them.

Data from the EU, the EEA, or the UK is transferred to the United States.
Anthropic's addendum covers its processing with the European Commission's
Standard Contractual Clauses and the UK International Data Transfer Addendum.

***********
Your rights
***********

You can ask for a copy of what we hold about you, or ask us to correct, delete,
or stop using it: write to help@open-reaction-database.org. Tell us enough to
find it: for the editor, the email address or ORCID iD you sign in with; for
the viewer's log, your IP address and roughly when you visited; for the search,
a query's wording and roughly when you ran it.

Under the EU and UK General Data Protection Regulation, we rely on our
legitimate interests in running, improving, and studying a public research
resource, which you may object to, and, for the editor, on providing the
account you asked for *(to be confirmed)*. You can also complain to a data
protection authority.

*******
Changes
*******

Changes take effect when posted here; a change that widens what we keep or how
we use it applies only to what we collect afterward. Earlier versions are in
the `history of this page
<https://github.com/open-reaction-database/ord-schema/commits/main/docs/privacy.rst>`__.

**Effective date:** *(not yet in force)*
