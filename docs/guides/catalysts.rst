#####################
Catalysts and Ligands
#####################

A metal-catalyzed reaction combines a metal source, usually one or more ligands, and
sometimes an activation step before the substrates go in. The schema can record each of
these in more than one shape, and data recorded in different shapes does not answer the
same query. This guide gives one shape for each, with complete examples.

These are conventions: ``ord_schema.validations`` accepts every shape described here, and
the validation checks that do apply are named where they come up. The schema has no field
for the active species that forms from these inputs (see `issue #524
<https://github.com/open-reaction-database/ord-schema/issues/524>`__), so record what was
added and how, not what it became.

.. _catalyst-conventions:

**************
The convention
**************

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Field
     - Recommendation
   * - ``Compound.reaction_role``
     - ``CATALYST`` for every compound that makes up the catalyst: the metal source, each
       ligand, and a preformed complex. See :ref:`catalyst-roles`.
   * - ``Reaction.inputs``
     - One ``ReactionInput`` per addition. A metal source and a ligand added separately
       are separate inputs with distinct ``addition_order`` values; added together, from
       one stock solution or a premix, they are components of one input. See
       :ref:`catalyst-inputs`.
   * - ``Compound.identifiers``
     - A structural identifier for every component, with each bond from a neutral donor
       to the metal drawn as a dative bond and π-bound ligands drawn apart from the
       metal; for a commercial compound, also its ``NAME`` and ``CAS_NUMBER``. See
       :ref:`catalyst-identifiers`.
   * - ``Compound.amount``
     - The amount of each component as weighed or dispensed, in moles or mass, with
       ``is_limiting`` set on the limiting reactant. See :ref:`catalyst-loading`.
   * - ``ReactionInput.addition_order``, ``ReactionNotes.procedure_details``
     - A premix or prestir is ordered among the other additions, and its time and
       temperature go in the procedure details. See :ref:`catalyst-activation`.

.. _catalyst-roles:

**************
Reaction roles
**************

Give every compound that makes up the catalyst the ``CATALYST`` role: the metal source or
precatalyst, each ligand, and a preformed complex. ``REAGENT`` is for the stoichiometric
additives around them, such as the base.

Most of the screens and single-study datasets in ORD already record ligands this way, and
a few record them as ``REAGENT``. ``CATALYST`` is recommended because the ligand is part of the catalyst that a screen
varies, and a query for a reaction's catalyst should return its ligand along with its
metal.

The role follows what the compound does in the reaction, not what it is.
Triphenylphosphine is a ``CATALYST`` as a ligand on palladium and a ``REAGENT`` in an Appel
reaction, where it is consumed.

.. _catalyst-inputs:

********************************
Inputs and the order of addition
********************************

A ``ReactionInput`` is one addition: everything in it went into the vessel together.
Group the catalyst's components by how they were added, not by what they are:

- A metal source and a ligand added separately, as solids or as separate stock solutions,
  are separate inputs. Give each a distinct ``addition_order``, in the order they went in.
- A metal source and a ligand added together, from one stock solution or a premix, are
  components of one input, along with the solvent they are dissolved in.

Both shapes appear in ORD, and each is right for the procedure it describes. Don't record
a metal and a ligand that were dispensed separately as one input, or split a premixed
solution into one input per compound.

Two validation checks read this structure. A reaction with more than one input, each
holding a single compound, draws a warning unless every input has a distinct
``addition_order``. A reaction whose only input holds more than one ``REACTANT``,
``REAGENT``, or ``CATALYST`` draws a suggestion to record separate additions as separate
inputs. :doc:`/schema` lists both.

Name each input for what it holds, such as ``catalyst`` or ``catalyst solution``, so that
a reader can tell the inputs apart.

.. _catalyst-identifiers:

***********
Identifiers
***********

Give every component a structural identifier (``SMILES``, ``CXSMILES``, or ``MOLBLOCK``)
so that it can be found by structure search, and add the identifiers that pin down a
commercial product. A compound identified by ``NAME`` alone draws a validation warning.
:doc:`compound_identifiers` covers how to obtain and check each identifier, including why
InChI is not yet recommended for metal complexes; this section covers the choices
specific to catalysts.

Ligands
=======

A free ligand is an ordinary organic molecule: record its ``SMILES`` and its ``NAME``,
and its ``CAS_NUMBER`` if it was bought. For a ligand made in house, add a
``preparations`` entry with type ``SYNTHESIZED``; if the dataset also records that
synthesis, put its ``reaction_id`` in the same entry.

Complexes
=========

Draw a complex as one connected structure, with each bond from a neutral donor (a
phosphine, an amine, a pyridine, a carbene) to the metal written as a dative bond, ``->``
in SMILES. :ref:`dative-bonding` gives the recipe: draw the complex with plain single
bonds, then convert the donor bonds with ``message_helpers.set_dative_bonds``. It
converts a bond only from a donor with more bonds than its usual valence, so draw an
amine donor with its hydrogens (``[NH2]``); its documentation covers carbon donors such
as carbenes.

ORD datasets draw complexes in three ways: with dative bonds, with plain single bonds
(sometimes with formal charges added to satisfy valence), and as disconnected fragments,
the form PubChem and many suppliers give. Dative bonds are recommended because they keep
the complex connected without changing any atom's charge or hydrogen count. The other
two do not:

- A phosphine drawn with a plain single bond to the metal has four bonds, and RDKit reads
  it as a five-valent phosphorus with an added hydrogen, without a warning. The structure
  ORD stores is then not the complex.
- A pyridine drawn with a plain single bond to the metal cannot be kekulized. Validation
  warns, and ORD derives no canonical SMILES for the compound, so structure search cannot
  find it.
- Formal charges added to satisfy valence describe a charge separation that the complex
  does not have.
- Disconnected fragments, such as ``[Pd]`` beside two free phosphines, no longer say which
  ligand is bound to the metal, and the complex reads as a mixture.

RDKit writes dative bonds in two ways. ``Chem.MolToSmiles`` writes them inline, as
``->``. ``Chem.MolToCXSmiles``, and the canonical SMILES that ORD derives for each
compound, write them as a coordinate-bond block after the SMILES, ``|C:...|``. Both
describe the same molecule, and ORD reads either. Record a string with an inline arrow as
``SMILES`` and one with a ``|C:...|`` block as ``CXSMILES``: validation warns when a
``SMILES`` identifier carries an extension block. One of the two is enough. If a compound
has more than one structural identifier, validation compares them and warns when they
describe different structures.

π-bound ligands
===============

SMILES has no notation for a bond from a metal to a π system, such as the alkenes of dba
in Pd\ :sub:`2`\ (dba)\ :sub:`3` or of cod in Ni(cod)\ :sub:`2`, an allyl, or an arene.
For these, record the metal and the π-bound ligands as disconnected fragments, the form
suppliers and PubChem give, and record ``NAME`` and ``CAS_NUMBER`` so that the product is
unambiguous. :ref:`dative-bonding` gives the drawing for ferrocenes.

MOLBLOCK
========

A ``MOLBLOCK`` keeps the atom coordinates of a drawing, and ORD returns a recorded
``MOLBLOCK`` as deposited rather than regenerating one. Use it when the structure comes
from a drawing package and its layout is worth keeping. RDKit reads it with the same
valence rules as SMILES, so its metal-donor bonds should also be dative: bond type 9 in a
V3000 block, which RDKit writes and reads.

A V3000 block can also record a bond to a π system as a multicenter bond, and RDKit reads
it, but the SMILES that ORD derives from it attaches the metal to placeholder atoms
(``*``) rather than to the ligand. Structure search then does not find the ligand bound
to the metal, so the disconnected SMILES above is still the recommended structure for
these compounds.

Names and CAS numbers
=====================

For a commercial compound, add its ``NAME`` as the supplier lists it, such as ``XPhos Pd
G3``, and its ``CAS_NUMBER``. These pin down the product and catch a drawing error: the
generations of a Buchwald palladacycle differ by only a few atoms, and a solvate such as
Pd\ :sub:`2`\ (dba)\ :sub:`3`·CHCl\ :sub:`3` has its own CAS number. Neither
replaces the structure, since neither can be searched by structure. The supplier, catalog
number, and lot go in the compound's ``source``; the lot is worth recording for a metal
source whose purity varies, such as Pd\ :sub:`2`\ (dba)\ :sub:`3`.

.. _catalyst-loading:

****************
Catalyst loading
****************

Record the amount of each catalyst component as it was weighed or dispensed, in moles or
mass, and set ``is_limiting`` on the limiting reactant. The loading follows from those two
amounts: 0.02 mmol of catalyst against 1.0 mmol of limiting reactant is 2 mol%. The schema
has no field for a loading, so when a source reports only mol%, compute the amount from
the limiting reactant's amount and record that.

- Record the amount of the compound as drawn. For a dimer such as
  Pd\ :sub:`2`\ (dba)\ :sub:`3` or [Pd(allyl)Cl]\ :sub:`2`, the palladium loading is twice
  the compound's loading. Sources differ in which of the two they report, and the amount
  of the compound leaves no doubt.
- A component dispensed as a stock solution goes in one input with its solvent: the
  solute's amount in moles and the solvent's volume. Set ``volume_includes_solutes`` on
  the solvent when the solution was made up to that volume.
- The ligand-to-metal ratio follows from the two amounts and needs no field of its own.
- The unmeasured amount type ``CATALYTIC`` is for a catalyst added in a small amount that
  was not measured. Use it only then.

.. _catalyst-activation:

*****************************
Activation and prestirring
*****************************

Most activation needs nothing beyond the inputs. A palladacycle activated by the
reaction's base, or a palladium(II) salt reduced in the reaction, is described by the
compounds already recorded.

When the metal source and the ligand are stirred together before the substrates are
added, record that step through the inputs:

- Premixed in a separate vial and then transferred: one input holding the metal source,
  the ligand, and the solvent, with an ``addition_order`` that places it among the other
  additions.
- Prestirred in the reaction vessel: the inputs added before the prestir have a lower
  ``addition_order`` than those added after it.

The schema has no field for the time between two additions or the temperature during it.
Put the prestir time and temperature, and anything else about the activation, in
``notes.procedure_details``.

********
Examples
********

Each example is a complete ``Reaction`` in protocol buffer text format, as written by
``message_helpers.save_message`` to a ``.pbtxt`` file; replace the placeholder
``provenance`` with your own. All four record the same Buchwald-Hartwig amination of
4-bromotoluene with morpholine, so that they differ only in the catalyst.

A commercial palladium source with a separate ligand
====================================================

Pd\ :sub:`2`\ (dba)\ :sub:`3` and XPhos were weighed into the vial one after the other, so
each is its own input with its own ``addition_order``, and both have the ``CATALYST``
role. Because dba is π-bound, Pd\ :sub:`2`\ (dba)\ :sub:`3` is drawn as fragments and
pinned down by its name and CAS number. 0.01 mmol of Pd\ :sub:`2`\ (dba)\ :sub:`3` against
1.0 mmol of 4-bromotoluene is 1 mol%, or 2 mol% palladium, and 0.04 mmol of XPhos gives
two ligands per palladium.

.. code-block:: text

   inputs {
     key: "Pd2(dba)3"
     value {
       components {
         identifiers { type: NAME value: "tris(dibenzylideneacetone)dipalladium(0)" }
         identifiers { type: CAS_NUMBER value: "51364-51-3" }
         identifiers {
           type: SMILES
           value: "O=C(/C=C/c1ccccc1)/C=C/c1ccccc1.O=C(/C=C/c1ccccc1)/C=C/c1ccccc1.O=C(/C=C/c1ccccc1)/C=C/c1ccccc1.[Pd].[Pd]"
         }
         amount { moles { value: 0.01 units: MILLIMOLE } }
         reaction_role: CATALYST
       }
       addition_order: 1
     }
   }
   inputs {
     key: "XPhos"
     value {
       components {
         identifiers { type: NAME value: "XPhos" }
         identifiers { type: CAS_NUMBER value: "564483-18-7" }
         identifiers {
           type: SMILES
           value: "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1"
         }
         amount { moles { value: 0.04 units: MILLIMOLE } }
         reaction_role: CATALYST
       }
       addition_order: 2
     }
   }
   inputs {
     key: "base"
     value {
       components {
         identifiers { type: NAME value: "sodium tert-butoxide" }
         identifiers { type: SMILES value: "CC(C)(C)[O-].[Na+]" }
         amount { moles { value: 1.4 units: MILLIMOLE } }
         reaction_role: REAGENT
       }
       addition_order: 3
     }
   }
   inputs {
     key: "substrates in toluene"
     value {
       components {
         identifiers { type: NAME value: "4-bromotoluene" }
         identifiers { type: SMILES value: "Cc1ccc(Br)cc1" }
         amount { moles { value: 1.0 units: MILLIMOLE } }
         reaction_role: REACTANT
         is_limiting: true
       }
       components {
         identifiers { type: NAME value: "morpholine" }
         identifiers { type: SMILES value: "C1COCCN1" }
         amount { moles { value: 1.2 units: MILLIMOLE } }
         reaction_role: REACTANT
       }
       components {
         identifiers { type: NAME value: "toluene" }
         identifiers { type: SMILES value: "Cc1ccccc1" }
         amount { volume { value: 2 units: MILLILITER } }
         reaction_role: SOLVENT
       }
       addition_order: 4
     }
   }
   conditions {
     temperature {
       control { type: OIL_BATH }
       setpoint { value: 100 units: CELSIUS }
     }
   }
   outcomes {
     reaction_time { value: 16 units: HOUR }
     products {
       identifiers { type: SMILES value: "Cc1ccc(N2CCOCC2)cc1" }
       is_desired_product: true
       reaction_role: PRODUCT
     }
   }
   provenance {
     record_created {
       time { value: "2026-12-04T12:00:00+00:00" }
       person { name: "Example Submitter" email: "submitter@example.com" }
     }
   }

A preformed precatalyst
=======================

XPhos Pd G3 is one compound, so it is one component, drawn with dative bonds from
phosphorus and nitrogen to palladium. The SMILES is the output of the
:ref:`dative-bonding` recipe. The same structure as a ``CXSMILES``, which is how ORD
writes it, is::

   CC(C)c1cc(C(C)C)c(-c2ccccc2[P](C2CCCCC2)(C2CCCCC2)[Pd]2([NH2]c3ccccc3-c3cccc[c]32)[O]S(C)(=O)=O)c(C(C)C)c1 |C:16.31,30.32|

Record one or the other, not both.

.. code-block:: text

   inputs {
     key: "XPhos Pd G3"
     value {
       components {
         identifiers { type: NAME value: "XPhos Pd G3" }
         identifiers { type: CAS_NUMBER value: "1445085-55-1" }
         identifiers {
           type: SMILES
           value: "CC(C)c1cc(C(C)C)c(-c2ccccc2[P](C2CCCCC2)(C2CCCCC2)->[Pd]2(<-[NH2]c3ccccc3-c3cccc[c]32)[O]S(C)(=O)=O)c(C(C)C)c1"
         }
         amount { moles { value: 0.02 units: MILLIMOLE } }
         reaction_role: CATALYST
       }
       addition_order: 1
     }
   }
   inputs {
     key: "base"
     value {
       components {
         identifiers { type: NAME value: "sodium tert-butoxide" }
         identifiers { type: SMILES value: "CC(C)(C)[O-].[Na+]" }
         amount { moles { value: 1.4 units: MILLIMOLE } }
         reaction_role: REAGENT
       }
       addition_order: 2
     }
   }
   inputs {
     key: "substrates in toluene"
     value {
       components {
         identifiers { type: NAME value: "4-bromotoluene" }
         identifiers { type: SMILES value: "Cc1ccc(Br)cc1" }
         amount { moles { value: 1.0 units: MILLIMOLE } }
         reaction_role: REACTANT
         is_limiting: true
       }
       components {
         identifiers { type: NAME value: "morpholine" }
         identifiers { type: SMILES value: "C1COCCN1" }
         amount { moles { value: 1.2 units: MILLIMOLE } }
         reaction_role: REACTANT
       }
       components {
         identifiers { type: NAME value: "toluene" }
         identifiers { type: SMILES value: "Cc1ccccc1" }
         amount { volume { value: 2 units: MILLILITER } }
         reaction_role: SOLVENT
       }
       addition_order: 3
     }
   }
   conditions {
     temperature {
       control { type: OIL_BATH }
       setpoint { value: 100 units: CELSIUS }
     }
   }
   outcomes {
     reaction_time { value: 16 units: HOUR }
     products {
       identifiers { type: SMILES value: "Cc1ccc(N2CCOCC2)cc1" }
       is_desired_product: true
       reaction_role: PRODUCT
     }
   }
   provenance {
     record_created {
       time { value: "2026-12-04T12:00:00+00:00" }
       person { name: "Example Submitter" email: "submitter@example.com" }
     }
   }

A catalyst formed in situ from a metal salt and a ligand
========================================================

Pd(OAc)\ :sub:`2` and XPhos were stirred together in toluene for 10 minutes at room
temperature, and the solution was then added to the substrates and base. The premix is
one input holding both catalyst components and their solvent, added after the substrates;
the prestir is described in the procedure details.

.. code-block:: text

   inputs {
     key: "substrates and base in toluene"
     value {
       components {
         identifiers { type: NAME value: "4-bromotoluene" }
         identifiers { type: SMILES value: "Cc1ccc(Br)cc1" }
         amount { moles { value: 1.0 units: MILLIMOLE } }
         reaction_role: REACTANT
         is_limiting: true
       }
       components {
         identifiers { type: NAME value: "morpholine" }
         identifiers { type: SMILES value: "C1COCCN1" }
         amount { moles { value: 1.2 units: MILLIMOLE } }
         reaction_role: REACTANT
       }
       components {
         identifiers { type: NAME value: "sodium tert-butoxide" }
         identifiers { type: SMILES value: "CC(C)(C)[O-].[Na+]" }
         amount { moles { value: 1.4 units: MILLIMOLE } }
         reaction_role: REAGENT
       }
       components {
         identifiers { type: NAME value: "toluene" }
         identifiers { type: SMILES value: "Cc1ccccc1" }
         amount { volume { value: 1 units: MILLILITER } }
         reaction_role: SOLVENT
       }
       addition_order: 1
     }
   }
   inputs {
     key: "catalyst premix"
     value {
       components {
         identifiers { type: NAME value: "palladium(II) acetate" }
         identifiers { type: CAS_NUMBER value: "3375-31-3" }
         identifiers { type: SMILES value: "CC(=O)O[Pd]OC(C)=O" }
         amount { moles { value: 0.02 units: MILLIMOLE } }
         reaction_role: CATALYST
       }
       components {
         identifiers { type: NAME value: "XPhos" }
         identifiers { type: CAS_NUMBER value: "564483-18-7" }
         identifiers {
           type: SMILES
           value: "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1"
         }
         amount { moles { value: 0.04 units: MILLIMOLE } }
         reaction_role: CATALYST
       }
       components {
         identifiers { type: NAME value: "toluene" }
         identifiers { type: SMILES value: "Cc1ccccc1" }
         amount { volume { value: 1 units: MILLILITER } }
         reaction_role: SOLVENT
       }
       addition_order: 2
     }
   }
   conditions {
     temperature {
       control { type: OIL_BATH }
       setpoint { value: 100 units: CELSIUS }
     }
   }
   notes {
     procedure_details: "Pd(OAc)2 and XPhos were stirred in toluene (1 mL) under nitrogen at room temperature for 10 min. The solution was added to a vial holding 4-bromotoluene, morpholine, and sodium tert-butoxide in toluene (1 mL), and the mixture was heated at 100 °C for 16 h."
   }
   outcomes {
     reaction_time { value: 16 units: HOUR }
     products {
       identifiers { type: SMILES value: "Cc1ccc(N2CCOCC2)cc1" }
       is_desired_product: true
       reaction_role: PRODUCT
     }
   }
   provenance {
     record_created {
       time { value: "2026-12-04T12:00:00+00:00" }
       person { name: "Example Submitter" email: "submitter@example.com" }
     }
   }

Stock solutions in a screen
===========================

In a plate-based screen, XPhos and Pd(OAc)\ :sub:`2` were dispensed as separate stock
solutions in 1,4-dioxane, ligand first, followed by a stock solution of the substrates
and one of the base. Each stock solution is one input holding the solute and its
solvent. 0.5 µmol of Pd(OAc)\ :sub:`2` against 10 µmol of 4-bromotoluene is 5 mol%, and
1.0 µmol of XPhos gives two ligands per palladium.

.. code-block:: text

   inputs {
     key: "XPhos stock solution"
     value {
       components {
         identifiers { type: NAME value: "XPhos" }
         identifiers { type: CAS_NUMBER value: "564483-18-7" }
         identifiers {
           type: SMILES
           value: "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1"
         }
         amount { moles { value: 1.0 units: MICROMOLE } }
         reaction_role: CATALYST
       }
       components {
         identifiers { type: NAME value: "1,4-dioxane" }
         identifiers { type: SMILES value: "C1COCCO1" }
         amount { volume { value: 50 units: MICROLITER } }
         reaction_role: SOLVENT
       }
       addition_order: 1
     }
   }
   inputs {
     key: "Pd(OAc)2 stock solution"
     value {
       components {
         identifiers { type: NAME value: "palladium(II) acetate" }
         identifiers { type: CAS_NUMBER value: "3375-31-3" }
         identifiers { type: SMILES value: "CC(=O)O[Pd]OC(C)=O" }
         amount { moles { value: 0.5 units: MICROMOLE } }
         reaction_role: CATALYST
       }
       components {
         identifiers { type: NAME value: "1,4-dioxane" }
         identifiers { type: SMILES value: "C1COCCO1" }
         amount { volume { value: 50 units: MICROLITER } }
         reaction_role: SOLVENT
       }
       addition_order: 2
     }
   }
   inputs {
     key: "substrate stock solution"
     value {
       components {
         identifiers { type: NAME value: "4-bromotoluene" }
         identifiers { type: SMILES value: "Cc1ccc(Br)cc1" }
         amount { moles { value: 10 units: MICROMOLE } }
         reaction_role: REACTANT
         is_limiting: true
       }
       components {
         identifiers { type: NAME value: "morpholine" }
         identifiers { type: SMILES value: "C1COCCN1" }
         amount { moles { value: 15 units: MICROMOLE } }
         reaction_role: REACTANT
       }
       components {
         identifiers { type: NAME value: "1,4-dioxane" }
         identifiers { type: SMILES value: "C1COCCO1" }
         amount { volume { value: 50 units: MICROLITER } }
         reaction_role: SOLVENT
       }
       addition_order: 3
     }
   }
   inputs {
     key: "base stock solution"
     value {
       components {
         identifiers { type: NAME value: "sodium tert-butoxide" }
         identifiers { type: SMILES value: "CC(C)(C)[O-].[Na+]" }
         amount { moles { value: 20 units: MICROMOLE } }
         reaction_role: REAGENT
       }
       components {
         identifiers { type: NAME value: "tetrahydrofuran" }
         identifiers { type: SMILES value: "C1CCOC1" }
         amount { volume { value: 10 units: MICROLITER } }
         reaction_role: SOLVENT
       }
       addition_order: 4
     }
   }
   conditions {
     temperature {
       control { type: DRY_ALUMINUM_PLATE }
       setpoint { value: 100 units: CELSIUS }
     }
   }
   outcomes {
     reaction_time { value: 16 units: HOUR }
     products {
       identifiers { type: SMILES value: "Cc1ccc(N2CCOCC2)cc1" }
       is_desired_product: true
       reaction_role: PRODUCT
     }
   }
   provenance {
     record_created {
       time { value: "2026-12-04T12:00:00+00:00" }
       person { name: "Example Submitter" email: "submitter@example.com" }
     }
   }
