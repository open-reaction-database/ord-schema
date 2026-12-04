:orphan:

##############
Privacy notice
##############

.. warning::

   **DRAFT — not adopted, not in force.** Written to start a conversation, not
   to end one. The natural-language search records nothing described here until
   this notice, or something it becomes, is published alongside it.

.. admonition:: Open before adoption

   - **Who is responsible.** The project is not a legal entity, so the people
     responsible for these records have to be named (see `Who we are`_). The
     legal bases under `Your rights`_ are a first draft for whoever advises on
     that.
   - **Where the search's records go.** What this notice says about the
     natural-language search's records — the private store, the audit log, the
     deletion dates — holds only for the store described under `Who can read
     the search's records`_. The viewer's option to write them to its general
     log instead (``ORD_VIEWER_ASK_LOG=stdout``) must be off, or gone, first.
   - **What the redacted copy keeps.** See the placeholder under `How long the
     search's records are kept`_.
   - **Deleting an editor account.** See the placeholder under `How long the
     editor keeps it`_.
   - **What the search must do at launch.** Create the session identifier as
     `What a session is`_ describes; offer the feedback `What the search
     keeps`_ lists, or drop it from the list; make each month's redacted copy
     once and never rewrite it, since the six-year limit depends on that; and
     delete any copy taken out of the store for analysis once the analysis is
     done.
   - **The earlier site.** The site this one replaced used Google Analytics.
     Decide whether to delete what that property still holds, and whether to
     say so here.
   - **Sign-in providers.** The editor's code handles GitHub and ORCID
     sign-ins; confirm that the Auth0 tenant offers no others.

****************
What this covers
****************

This notice covers the Open Reaction Database's website:

- **open-reaction-database.org**, where you browse the database and search it,
  in a structured form or in plain English; and
- **editor.open-reaction-database.org**, where you sign in to prepare datasets
  for submission.

The documentation and the project's GitHub repositories are run by other
services under their own policies; see `Other services`_.

**********
Who we are
**********

The Open Reaction Database Project is an open-source project, not a legal
entity. The website is run by its maintainers, *(names to be filled in)*, who
are responsible for the records described here ("we", "us"). You can reach us
at help@open-reaction-database.org.

********
In short
********

.. list-table::
   :header-rows: 1
   :widths: 25 45 30

   * - Where
     - What we keep
     - For how long
   * - Every page
     - An access log: IP address, browser, and the address requested
     - 90 days
   * - Browsing and the structured search
     - Nothing beyond the access log
     - —
   * - The natural-language search
     - Your query, what it was translated into, and how it went — with nothing
       that identifies you
     - One year; a redacted copy for five more
   * - The editor
     - Your account, and the datasets you make
     - Until you ask us to delete them

**********************
Everywhere on the site
**********************

The access log
==============

The web server notes each request to the site in its access log: the IP
address and browser it came from, the time, the address requested, and the
page that linked to it. The log is kept for **90 days**. We use it to keep the
site running and to find out what went wrong when it does not.

On open-reaction-database.org, a search's address is logged without what it
asked for, so the log shows that a search was run, not what it said. In the
editor, the address is logged whole.

To limit how often the natural-language search can be run, the server also
counts recent requests from each IP address. The count is held in memory and
not stored.

No analytics and no cookies
===========================

open-reaction-database.org uses no analytics service and sets no cookies. The
editor sets none of its own; signing in takes you to Auth0's sign-in page,
which sets the cookies it needs to sign you in (see `Your account`_).

What stays in your browser
==========================

- **Reactions you select** on open-reaction-database.org are kept in your
  browser's session storage, so the selection survives moving between pages.
  It is cleared when you close the tab, and reaches us only as part of a
  download you ask for.
- **Your sign-in** to the editor is kept in your browser's local storage, so
  you stay signed in. It lasts until you sign out, and at most 30 days, or 15
  if you do not use the editor in between.

**********************************
Browsing and the structured search
**********************************

Beyond the access log, we keep nothing about the reactions and datasets you
look at or what you search for in the structured search.

When a search names a compound, our server looks up the name with public
chemical name services: `PubChem <https://pubchem.ncbi.nlm.nih.gov>`__, the
NCI/CADD `Chemical Identifier Resolver
<https://cactus.nci.nih.gov/chemical/structure>`__, and `OPSIN
<https://www.ebi.ac.uk/opsin/>`__, in that order until one answers. They
receive the name and nothing else; the lookup is sent from our server, not your
browser.

***************************
The natural-language search
***************************

You can search the database in plain English: you describe the reactions you
want, and we translate that into a structured query — the kind you could build
yourself in the structured search — and run it. Unlike the structured search,
this one keeps a record of each query, because a translation improves only by
being shown where it went wrong.

What the search keeps
=====================

Each time you run a query, we record:

- **Your query**, as you typed it, and when you ran it.
- **Any structure you draw or paste** into it.
- **The structured query it was translated into**, including any attempt that
  failed and the error that rejected it, and the structure each compound name in
  it was matched to.
- **How it ended** — found reactions, matched nothing, refused, failed — and how
  many reactions came back. Where the model declined a query, we keep its
  explanation; where a query failed, we keep the error.
- **What it cost**: which model translated, how many tokens it used, and how
  long each step took.
- **Which version of the corpus and of our prompt** were in use, so an old
  record can be read correctly later.
- **A session identifier**, so the queries from one visit can be read together.
- **Your feedback**, if you leave any — a thumbs up or down and any comment with
  it.

We keep the summary we wrote of what your query found. We do not keep the
reactions it was drawn from; the stored structured query and corpus version
reproduce them on demand, and they are public database records in any case.

What a session is
-----------------

A session is one visit. When you arrive, we create a random identifier that
lives only for as long as you keep the page open, and attach it to the queries
you run while you are there. It is held by the open page alone, not in a cookie
or your browser's storage, not sent to us on any later visit, and not connected
to anything else about you. Reload the page and you have a new one; there is no
way for us — or for you — to link the two.

It exists for one reason: when a first query returns nothing and you rephrase
it, the rephrasing is the most useful thing in the whole record, and it is only
legible if we can see the two queries together.

What the search does not keep
=============================

We do not ask you to sign in, and there is nothing in these records that
identifies you:

- **No account, name, or email address.**
- **No IP address or browser.** Those are in the access log, which shows that a
  query was run, not what it said, and we do not use it to find out who ran
  one.
- **No cookie or mark that survives your visit.** Two visits by the same person
  are two unrelated sets of records to us, and we have no way to connect them.

Who else sees your query
========================

Translating your query means sending it to `Anthropic
<https://www.anthropic.com>`__, whose model writes the structured query; that is
how the search works at all. Anthropic processes it on our behalf under its
`Commercial Terms of Service
<https://www.anthropic.com/legal/commercial-terms>`__ and `Data Processing
Addendum <https://www.anthropic.com/legal/data-processing-addendum>`__, and
under those terms may not train its models on it. Once the search has run, the
model sees your query again beside a short summary of the result — how many
reactions or groups came back, and the first few of them — to write the summary
you read. A structure you draw or paste is not sent to Anthropic: the model sees
only a placeholder standing in for it, and the structure itself is used only in
our own search.

When the structured query names a compound, we look up the name as `Browsing
and the structured search`_ describes. The model decides what in your query is
a compound name, and it can be wrong: what is looked up is usually a compound
you named, but it can be any other part of your query, or all of it.

**Please do not type anything into the search that you would not want recorded,
read by us, or sent to the services above.** A query can be useful to us
without being about anything you need to keep private, and queries here are
about chemistry. If a query would name a colleague, an unpublished program, a
customer, or a compound you are not ready to disclose, please phrase it a
different way.

We do not filter what you type, and you should not rely on us to. The database
itself contains submitters' names, organizations, and email addresses as part of
each record's provenance, and searching for them is ordinary and supported, so a
query naming a person is not by itself out of place here.

What the search's records are for
=================================

1. **Running and fixing the search.** Diagnosing a bad result, finding a
   translation the grammar refused, and knowing what it costs to run.
2. **Making it better.** Queries that were translated badly become the basis for
   test cases. This is the main reason the log exists: a translation layer
   improves by being shown where it was wrong, and only real queries show that.
   Our test cases are public, so we write them ourselves rather than copying
   your query: a test case keeps what went wrong, not your wording, and names no
   person, organization, or unpublished compound.
3. **Research.** We may study and publish work on how people search a chemistry
   database in natural language, how they rephrase when a first attempt fails,
   and where the translation layer succeeds and fails. What we publish is
   summaries and aggregates — the kinds of queries people run, how often each
   kind succeeds, how rephrasing changes an outcome — and **never an individual
   query**, the queries from one visit, or a session identifier.

We do not release the queries themselves, as a dataset or in any other form,
under this notice.

How long the search's records are kept
======================================

Your query, the summary we wrote of what it found, and any comment you left with
your feedback are deleted automatically **one year** after you run it.

We also keep a redacted copy that leaves those three out and keeps everything
else: the outcome, timings, costs, versions, session identifier, your thumbs up
or down, and the structured query with the compound names and structures it
searched for. *(To be decided: whether the redacted copy also leaves out the
model's explanation when it declines a query and the error that ends a failed
one. Both can quote your query, so this notice has to say either that they are
removed or that they are kept.)* That copy is what the analysis runs on. It is
made from each month's records before they are deleted, and is itself deleted
automatically **five years** after it is made, so nothing from your query is
kept more than six years after you run it. The structured query carries
whatever compounds, people, or other terms your query named, so the redacted
copy is not anonymous in the way a count is.

Who can read the search's records
=================================

The records live in a private store with no public access. Only the maintainers
who administer the project's cloud account can read them, and every read from
the store is recorded in an audit log that is kept longer than the records
themselves. We read them only for the purposes above.

**********
The editor
**********

Your account
============

You sign in to the editor with `GitHub <https://github.com>`__ or `ORCID
<https://orcid.org>`__, through `Auth0 <https://auth0.com>`__, a sign-in service
run by Okta on our behalf. From it we receive, and keep:

- an identifier for your account;
- your GitHub username or ORCID iD; and
- your name, email address, and the address of your profile picture, where your
  GitHub or ORCID account shares them.

Auth0 keeps its own record of each sign-in, including the IP address and
browser it came from, under `Okta's privacy policy
<https://www.okta.com/privacy-policy/>`__. GitHub and ORCID handle your sign-in
with them under their own policies (see `Other services`_).

What you make
=============

The datasets, reactions, and templates you make in the editor are stored with
your account. You can see them, and so can the members of any group you share
them with. The members of a group you belong to can see your name, email
address, GitHub username or ORCID iD, and picture.

Your details in your reactions
==============================

Each reaction you start in the editor records you as its experimenter and as
the person who created the record, with your GitHub username, name, ORCID iD,
and email address. That is part of the reaction's provenance, and you can
change it before you submit.

When you submit
===============

The editor does not submit anything for you. You submit a dataset by opening a
pull request on GitHub to the `ord-data
<https://github.com/open-reaction-database/ord-data>`__ repository. Once it is
accepted, the dataset — its provenance included — is public, under the
`Creative Commons Attribution-ShareAlike 4.0
<https://creativecommons.org/licenses/by-sa/4.0/>`__ license. A dataset can be
corrected or removed after that, but earlier versions stay in the repository's
history and in any copy someone else has made.

How long the editor keeps it
============================

Your account and what you make in the editor are kept until you ask us to
delete them. Write to help@open-reaction-database.org, and we will delete your
account and everything stored with it within *(to be decided: how many days)*.
The editor's database keeps backups for 30 days, so a deleted account is gone
from those 30 days later. Deleting your account does not change a dataset you
have already submitted; see `When you submit`_.

**************
Other services
**************

- **The documentation**, at docs.open-reaction-database.org, is hosted by Read
  the Docs under its `privacy policy
  <https://about.readthedocs.com/privacy-policy/>`__.
- **Submissions, issues, and code** live on GitHub, under its `General Privacy
  Statement
  <https://docs.github.com/en/site-policy/privacy-policies/github-general-privacy-statement>`__.
- **ORCID sign-ins** are handled under ORCID's `privacy policy
  <https://info.orcid.org/privacy-policy/>`__.

******************
Where it is stored
******************

The site, its access log, the natural-language search's records, and the
editor's database are stored with Amazon Web Services in the United States.
Auth0 holds the editor's sign-ins in the United States. So a visit from the
European Union, the European Economic Area, or the United Kingdom is
transferred outside it. Anthropic's Data Processing Addendum covers its
processing with the European Commission's Standard Contractual Clauses and the
UK International Data Transfer Addendum. PubChem and the Chemical Identifier
Resolver are run by the U.S. National Institutes of Health, and OPSIN by EMBL's
European Bioinformatics Institute in the United Kingdom; each receives only a
compound name.

***********
Your rights
***********

You can ask us for a copy of what we hold about you, to correct or delete it, to
restrict how we use it, or to stop using it. Write to us at
help@open-reaction-database.org.

- **For the editor**, we can find your account from your email address, GitHub
  username, or ORCID iD.
- **For the natural-language search**, we hold no account, no address, and no
  identifier that survives your visit, so we generally **cannot find your
  records** on our own — which is a consequence of collecting so little, not a
  refusal. We can act on a request once you tell us enough to find them: the
  wording of a query and roughly when you ran it.

Under the EU and UK General Data Protection Regulation, we rely on:

- **for the access log and the natural-language search**, our legitimate
  interests in operating, improving, and studying a public research resource.
  The research purpose is carried out under the safeguards the Regulation sets
  for scientific research, which is why we publish only summaries and
  aggregates. You may object to processing based on legitimate interests.
- **for the editor**, providing the account you asked for. *(To be confirmed.)*

You also have the right to complain to a data protection authority: in the EU
or EEA, the one where you live, work, or think the problem arose; in the United
Kingdom, the Information Commissioner's Office.

*******
Changes
*******

We may update this notice. Changes take effect when they are posted here, and a
change that widens what we keep or how we use it applies only to what we collect
after it is posted. Every earlier version is in the `history of this page
<https://github.com/open-reaction-database/ord-schema/commits/main/docs/privacy.rst>`__.

| **Effective date:** *(not yet in force)*
| **Contact:** help@open-reaction-database.org
