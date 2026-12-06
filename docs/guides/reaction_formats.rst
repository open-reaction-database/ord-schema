######################################
Reaction SMILES, RXN Files, and RInChI
######################################

Two converters move reactions between ORD datasets and the common structure-only
reaction formats:

* ``ord_schema.convert.scripts.convert_reaction_smiles`` reads and writes text files of
  reaction SMILES or CXSMILES, one reaction per line.
* ``ord_schema.convert.scripts.convert_rxn`` reads and writes MDL RXN files (one
  reaction, V2000 or V3000) and RDfiles (any number of reactions, with data fields).

A third, ``ord_schema.convert.scripts.convert_rinchi``, exports the RInChI and
RInChIKeys of each reaction; see `RInChI`_.

Both take ``--input`` and ``--output``. When ``--input`` is an ORD dataset (``.pb``,
``.pbtxt``, or ``.json``, optionally gzipped, or ``.parquet``) the reactions are
exported; otherwise the file is imported and ``--output`` must be a dataset.

These formats describe structures and reaction roles and little else, so an import gives
skeleton reactions to fill in, and an export keeps only what the format can hold.

*********
Importing
*********

.. code-block:: bash

   python -m ord_schema.convert.scripts.convert_rxn \
       --input reactions.rdf --output dataset.pbtxt \
       --name "Amide couplings" --description "Imported from reactions.rdf" \
       --email me@example.com --person-name "Ada Lovelace" --created-date 2026-12-04

Each reaction becomes a ``Reaction`` with:

* reactants and agents as components of one input, with unmeasured amounts, and
  products as the products of one outcome, each with a SMILES or CXSMILES identifier;
* agents recorded as ``REAGENT``, since neither format says which agent is a solvent or
  a catalyst;
* the reaction SMILES as a ``REACTION_SMILES`` or ``REACTION_CXSMILES`` identifier, with
  ``is_mapped`` set when it carries atom maps (written from the RXN block for RXN input);
* for RXN input, the RXN block itself as an ``RDFILE`` identifier, and the name line
  and any RDfile registry number (``$RIREG``/``$REREG``) as ``CUSTOM`` identifiers;
* for reaction SMILES input, any title after the reaction SMILES as a ``CUSTOM``
  identifier.

The output is validated unless ``--no-validate`` is given. The imported reactions pass
validation once ``--name``, ``--description``, ``--email``, ``--created-date``, and one
of ``--person-name``, ``--username``, or ``--orcid`` are given; amounts, conditions, and
outcomes can then be added in the editor or with a :doc:`template <templates>`.

Reaction SMILES files
=====================

Each line is ``<reaction SMILES>[ |<CXSMILES extension>|][<whitespace><title>]``. Blank
lines and lines starting with ``#`` are skipped::

   # Fischer esterification, atom mapped, with a title
   [CH3:1][C:2](=[O:3])[OH:4].[OH:5][CH2:6][CH3:7]>OS(=O)(=O)O>[CH3:1][C:2](=[O:3])[O:5][CH2:6][CH3:7].[OH2:4]  ester-1
   CC(=O)Cl.C[C@H](N)c1ccccc1>[K+].[K+].[O-]C([O-])=O>CC(=O)N[C@@H](C)c1ccccc1.[K+].[Cl-] |&1:5,f:2.3.4,6.7|

Stereo groups and coordinate bonds in a CXSMILES extension carry over to the
components. Fragment groups (``f:``) keep a salt such as K\ :sub:`2`\ CO\ :sub:`3` one
component rather than three.

RDfile data fields
==================

A data field is mapped when its name, after the last ``:`` and without an index such as
``(1)``, is one of these, it is the record's only field with that name, and its value
reads:

================  =================================================================
Field             Mapped to
================  =================================================================
``DOI``           ``provenance.doi``
``YIELD``         a percentage yield on the product, when there is exactly one
``TEMPERATURE``   ``conditions.temperature.setpoint``, when it has units (``25 C``)
``TIME``          the outcome's ``reaction_time``, when it has units (``2 h``)
================  =================================================================

Every other field, including one that could not be mapped, is kept as text in
``provenance.reaction_metadata`` under its field name. An RDfile record becomes one
reaction even when its fields describe several variations.

*********
Exporting
*********

.. code-block:: bash

   python -m ord_schema.convert.scripts.convert_reaction_smiles \
       --input dataset.pb.gz --output reactions.smi
   python -m ord_schema.convert.scripts.convert_rxn \
       --input dataset.pb.gz --output reactions.rdf

``convert_rxn`` writes an RDfile, or a single RXN file when ``--output`` ends in
``.rxn`` and the dataset holds one reaction. Each reaction's ``reaction_id`` follows its
reaction SMILES after a tab, or goes on the RXN name line.

The structures come from a recorded ``REACTION_CXSMILES`` or ``REACTION_SMILES``
identifier when there is a readable one, which keeps its atom maps, and otherwise are
generated from the components: reactants, then reagents, solvents, and catalysts as
agents, then products. Agents, when a reaction has any, go in a third count on the RXN
counts line, an extension of the V2000 format that RDKit reads and other readers may
not.

Only structures and reaction roles are written. Lost on export:

* amounts, conditions, workups, measurements, provenance, notes, and
  ``reaction_metadata``;
* the distinction between reagents, solvents, and catalysts, which all become agents;
* components with no readable structure, such as a ligand recorded by name alone (the
  converter warns for each reaction that has one);
* fragment grouping within an agent, written as separate agents, and the drawing
  coordinates of an imported RXN block.

A reaction with neither a readable reactant nor a readable product is skipped with a
warning.

******
RInChI
******

`RInChI <https://www.inchi-trust.org/downloads/>`__, the IUPAC Reaction InChI, is an
identifier built from the standard InChIs of a reaction's components. It is an
identifier rather than an exchange format, and its keys are hashes, so this converter
only exports.

.. code-block:: bash

   python -m ord_schema.convert.scripts.convert_rinchi \
       --input dataset.pb.gz --output rinchis.tsv

The output is a tab-separated table with a header row and one row per reaction:

=====================  ==============================================================
Column                 Contents
=====================  ==============================================================
``reaction_id``        the reaction's ``reaction_id``, or empty
``rinchi``             the RInChI, starting ``RInChI=1.00.1S/``
``long_rinchikey``     the Long-RInChIKey, which lists each component's InChIKey
``short_rinchikey``    the fixed-length Short-RInChIKey
``web_rinchikey``      the Web-RInChIKey, which ignores roles and reaction direction
=====================  ==============================================================

Each reaction's RInChI is computed from the RXN block ``convert_rxn`` exports for it, so
it holds the same structures and roles, and loses what that export loses (see
`Exporting`_). RInChI also does not tell reagents, solvents, and catalysts apart: all
are agents. ORD does not record whether a reaction is an equilibrium, so every reaction
is written as a forward one: ``/d+``, or ``/d-`` when RInChI lists the products first.
RAuxInfo, which records drawing coordinates, is not written.

The computation follows the RInChI 1.00 technical manual and uses the InChI library
bundled with RDKit, so it needs no other software. ``ord_schema.convert.rinchi`` also
computes the RInChI of any V2000 RXN block or list of InChIs. Its tests check the
manual's worked examples and reference outputs from the RInChI library's own test suite.
