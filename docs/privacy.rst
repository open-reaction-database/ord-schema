:orphan:

##############
Privacy notice
##############

.. warning::

   **DRAFT — not adopted, not in force.** The natural-language search records
   nothing described here until this notice, or something it becomes, is
   published alongside it.

.. admonition:: Open before adoption

   - Name the people responsible and who administers the cloud and Auth0
     accounts; confirm the legal bases.
   - Decide the placeholders in the text.
   - The search: write its records only to the private store (the viewer's
     ``ORD_VIEWER_ASK_LOG=stdout`` off); build the session identifier and
     feedback or drop them; make each month's copy once, never rewrite it, and
     delete analysis copies when done.
   - The editor: confirm its sign-in options and how long Auth0 keeps sign-in
     records; decide how to answer a request to remove someone from a published
     dataset.
   - Name the safeguards for transfers other than Anthropic's, and decide what
     to do with the earlier site's Google Analytics data.

This notice covers the Open Reaction Database website: the viewer at
open-reaction-database.org, where anyone can browse and search the database,
and the editor at editor.open-reaction-database.org, where you sign in to
prepare datasets. The project is not a legal entity; the site is run by its
maintainers, *(names to be filled in)* ("we"). Contact us at
help@open-reaction-database.org.

**************
Using the site
**************

The site loads no analytics or advertising scripts. The editor keeps you signed
in for up to 30 days with a cookie and your browser's storage; the site sets no
other cookies. Reactions you select in the viewer stay in your browser until
you close the tab.

Our servers log each request and delete the logs after **90 days**. The
viewer's log records your IP address, browser, the pages you open, and where
you came from, but not what you search for; the editor's records what was
requested, but not your IP address. We use the logs to keep the site running and to count visits as
totals.

When you search for or look up a compound by name, our server sends the name
to a public chemical name service (see `Services we use`_).

***************************
The natural-language search
***************************

This search turns a question in plain English into a structured query. Unlike
the rest of the site, it records each query, because the translation improves
only by seeing where it went wrong.

It records your query and any structure you add, the structured query it
became, how it went, a session identifier, and any feedback you leave. It
records no account, IP address, or cookie, and no name or email address unless
you type one. The session identifier is random and lasts only while the page
is open, so we can read one visit's queries together but cannot link two
visits.

Your query goes to Anthropic, whose model translates it and writes the summary
you read; a structure you draw or paste is not sent. The model can mistake any
word for a compound name, which is then looked up as above. **Please do not
type anything you would not want recorded, read by us, or sent to these
services.**

We use the records to run and fix the search, to write test cases from queries
it got wrong (in our own words, since test cases are public), and for research,
of which we publish only summaries and aggregates, never a query or a visit.

Your query, our summary, and any comment you leave are deleted after **one
year**. A copy without them is kept for analysis and deleted within **six
years**; it still holds the structured query, which can name what you asked
about. *(To be decided: whether that copy also drops the model's explanations
and error messages, which can quote your query.)* The records are in a private
store that only the maintainers who run the project's cloud account can read,
and every read is logged.

**********
The editor
**********

You sign in through Auth0 with an email address and password or a Google,
GitHub, or ORCID account. We keep an account identifier, your GitHub username
or ORCID iD, and the name, email address, and picture your account shares.
Members of your groups see these, and the datasets you share with them.

Each reaction you start from scratch names you, with these details, as its
experimenter and creator. You can change them before you submit, but the
creator must have an email address. You submit by opening a pull request on the
public `ord-data <https://github.com/open-reaction-database/ord-data>`__
repository on GitHub, so from then on the dataset and these details are public
and stay in its history. Accepted datasets are published under `CC BY-SA 4.0
<https://creativecommons.org/licenses/by-sa/4.0/>`__.

We keep your account and your work until you ask us to delete them, which we do
within *(to be decided: how many days)*; backups follow 30 days later.

***************
Services we use
***************

- **Amazon Web Services** hosts the site and our records in the United States.
- **Anthropic** translates natural-language queries under its `Commercial Terms
  <https://www.anthropic.com/legal/commercial-terms>`__ and `Data Processing
  Addendum <https://www.anthropic.com/legal/data-processing-addendum>`__, which
  do not allow it to train on them.
- **Auth0** handles editor sign-in under `Okta's privacy policy
  <https://www.okta.com/privacy-policy/>`__, with Google, GitHub, or ORCID if
  you choose one; the editor's pages contact them and load your picture from
  them.
- **PubChem**, the **NCI/CADD Chemical Identifier Resolver**, **OPSIN**, and,
  from the editor, **eMolecules** look up compound names.
- **GitHub** hosts submissions under its `privacy statement
  <https://docs.github.com/en/site-policy/privacy-policies/github-general-privacy-statement>`__,
  **Hugging Face** mirrors the published data, and **Read the Docs** hosts the
  documentation under its `privacy policy
  <https://about.readthedocs.com/privacy-policy/>`__.

Data from the EU, the EEA, or the UK is transferred to the United States;
Anthropic's addendum covers its part with standard contractual clauses.

***********
Your rights
***********

Write to help@open-reaction-database.org to get a copy of what we hold about
you, or to have it corrected, deleted, or no longer used. Tell us how to find
it: your sign-in email address or ORCID iD for the editor, your IP address and
when you visited for the logs, or a query's wording and when you ran it for the
search.

Under the EU and UK General Data Protection Regulation, we rely on our
legitimate interests in running, improving, and studying a public research
resource, which you may object to, and, for the editor, on providing the
account you asked for *(to be confirmed)*. You can also complain to a data
protection authority.

*******
Changes
*******

Changes take effect when posted here; one that widens what we keep or how we
use it applies only to what we collect afterward. Earlier versions are in this
page's `history
<https://github.com/open-reaction-database/ord-schema/commits/main/docs/privacy.rst>`__.

**Effective date:** *(not yet in force)*
