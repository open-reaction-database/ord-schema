#################################
Upgrading from an earlier release
#################################

Data written with an earlier release of
`ord-schema <https://pypi.org/project/ord-schema/>`__, and code written against one,
may need changes to work with the current release. This page describes how to bring a
dataset forward and lists the changes that break data or code, each with the pull
request that made it. The
`releases <https://github.com/open-reaction-database/ord-schema/releases>`__ page has
the notes for every release.

*******************
Upgrading a dataset
*******************

Binary and text files record fields differently. ``.pb`` and ``.binpb`` files, gzipped
or not, store the *numbers* of fields and enum values, while ``.pbtxt``, ``.txtpb``, and
``.json`` files store their *names*. A renamed field or enum value keeps its number, so a binary file
written by an earlier release reads under the current one, with the new names. A text
file that spells an old name fails to parse::

   ValueError: error parsing dataset.pbtxt: 5:11 : '    type: NAME': Enum type
   "ord.ReactionIdentifier.ReactionIdentifierType" has no value named NAME.

To upgrade a dataset:

#. Find the release that wrote it, and read each row of :ref:`breaking-changes` from
   that release to the current one.

#. If the dataset is a text file, convert it to binary with the release that wrote it.
   Install that release in an environment of its own, under a Python version it
   supports (see the *Install* rows below); 0.3.37, for example, installs under
   Python 3.10:

   .. code-block:: bash

      $ python3.10 -m venv old-ord-schema
      $ old-ord-schema/bin/pip install "ord-schema==0.3.37"

   Releases 0.3.28 through 0.3.81 depend on ``psycopg2``, whose build from source
   needs PostgreSQL's ``pg_config`` on ``PATH``.

   Then load the file and save it as binary with that environment's Python:

   .. code-block:: python

      from ord_schema import message_helpers
      from ord_schema.proto import dataset_pb2

      dataset = message_helpers.load_message("dataset.pbtxt", dataset_pb2.Dataset)
      message_helpers.write_message(dataset, "dataset.pb.gz")

   ``write_message`` is the name ``save_message`` had before 0.6.29.

#. Install the current release and validate the binary file with it:

   .. code-block:: bash

      $ pip install --upgrade ord-schema
      $ python -m ord_schema.scripts.validate_dataset --input_pattern "dataset.pb.gz"

   Validation has gained requirements over time (the *Validation* rows below), so a
   dataset that passed under the release that wrote it can fail under the current one,
   with errors such as ``Reaction requires provenance`` or ``Dataset name is
   required``.

#. Fix what validation reports, and update code that names a type, field, enum value,
   function, or module that the table lists as renamed or removed.
   ``datasets.load_dataset`` and ``datasets.save_dataset`` choose the format from the
   suffix, so loading the binary file and saving it under a ``.pbtxt`` name gives a
   text file, with the current names, to edit.

#. Optionally, convert the dataset to Parquet, the format the ORD stores datasets in:

   .. code-block:: bash

      $ python -m ord_schema.scripts.pb_to_parquet_dataset dataset.pb.gz --output dataset.parquet

   A Parquet dataset needs a name and a description, which ``--name`` and
   ``--description`` supply when the input lacks them. It holds reactions, not
   ``reaction_ids``, so a dataset that lists only ``reaction_ids`` stays in a protobuf
   format.

Datasets written before 0.3.0 need one more step first. That release renumbered fields
(:pr:`557`), so a binary file from an earlier release does not read correctly under it
or any later one. The repository at tags ``v0.3.0`` through ``v0.3.15`` holds
``ord_schema/scripts/migrate_schema.py``, which converts datasets from the 0.2.15 schema
to the 0.3.0 schema (flags ``--input_pattern`` and ``--output_dir``); :pr:`628` removed
it in 0.3.16.

******************************
Helpers for upgrading datasets
******************************

``ord_schema.datasets``
   ``load_dataset`` and ``save_dataset`` read and write ``.pb``, ``.binpb``,
   ``.pbtxt``, ``.txtpb``, and ``.json`` files, each optionally gzipped, and
   ``.parquet`` files. For a ``.parquet`` file, ``load_dataset`` returns a streaming
   ``parquet.DatasetView``; pass ``as_dataset=True`` for a ``Dataset`` message.

``ord_schema.scripts.pb_to_parquet_dataset``
   Writes one Parquet dataset from one or more files in the other formats, carrying
   the first file's name, description, and ID unless ``--name``, ``--description``, or
   ``--dataset-id`` overrides them.

``ord_schema.scripts.validate_dataset``
   Validates every file that ``--input_pattern`` matches, in any format.
   ``--validate_ids`` also requires well-formed dataset and reaction IDs.

``ord_schema.updates``
   ``update_dataset`` gives a ``Dataset`` message a canonical ``dataset_id``, and each
   reaction a canonical ``reaction_id``, where one is missing or malformed. It rewrites
   references between reactions to match, and adds a ``record_modified`` event to each
   reaction it changes. ``update_parquet_dataset`` does the same for a Parquet file. It
   changes no other field: nothing in the package rewrites a renamed field or enum
   value, which the binary round trip above handles.

.. _breaking-changes:

****************
Breaking changes
****************

Each row names the first release to carry the change. *Schema* rows change the
``.proto`` definitions, *Validation* rows change what validation accepts, *Python* rows
change the package's modules and scripts, *Install* rows change what an install needs,
and *ORM* rows change ``ord_schema.orm``.

.. list-table::
   :header-rows: 1
   :widths: 10 13 65 12

   * - Release
     - Area
     - Change
     - PR
   * - 0.3.0
     - Schema
     - Several nested messages became nested enums, and fields of ``Vessel`` were
       renumbered. Binary files from earlier releases do not read correctly; convert
       them with ``migrate_schema.py`` as described above.
     - :pr:`557`
   * - 0.3.26
     - Install
     - Requires Python 3.9 or later.
     - :pr:`641`
   * - 0.3.38
     - ORM
     - The mapper classes are generated from the schema rather than written out, so
       ``from ord_schema.orm.mappers import Compound, Reaction`` no longer works.
       Import ``Mappers`` from ``ord_schema.orm.mappers`` and use ``Mappers.Compound``,
       ``Mappers.Reaction``, and so on.
     - :pr:`656`
   * - 0.3.38
     - Schema
     - Nested types renamed:

       * ``ReactionIdentifier.IdentifierType`` to ``ReactionIdentifierType``
       * ``CompoundIdentifier.IdentifierType`` to ``CompoundIdentifierType``
       * ``CompoundPreparation.PreparationType`` to ``CompoundPreparationType``
       * ``TemperatureConditions.Measurement`` to ``TemperatureMeasurement``, and its
         ``MeasurementType`` to ``TemperatureMeasurementType``
       * ``PressureConditions.Measurement`` to ``PressureMeasurement``, and its
         ``MeasurementType`` to ``PressureMeasurementType``
       * ``ElectrochemistryConditions.Measurement`` to ``ElectrochemistryMeasurement``

       Field ``Compound.Source.id`` renamed to ``catalog_id``.
     - :pr:`656`
   * - 0.3.38
     - Install
     - Requires Python 3.10 or later.
     - :pr:`656`
   * - 0.3.40
     - Schema
     - Nested types renamed: ``ReactionWorkup.WorkupType`` to ``ReactionWorkupType``,
       and ``ProductMeasurement.MeasurementType`` to ``ProductMeasurementType``.
     - :pr:`664`
   * - 0.3.42
     - Schema
     - The ``.proto`` files import each other as ``ord-schema/proto/reaction.proto``
       rather than ``ord_schema/proto/reaction.proto``. The generated Python modules
       keep their names; this matters when compiling the ``.proto`` files yourself.
     - :pr:`665`
   * - 0.3.48
     - Schema
     - * ``ReactionIdentifier`` enum value ``NAME`` renamed to ``REACTION_TYPE``
       * ``Vessel.plate_id`` renamed to ``vessel_id``, and ``Vessel.plate_position``
         to ``position``
       * ``current`` and ``voltage`` in
         ``ElectrochemistryConditions.ElectrochemistryMeasurement`` are no longer in
         the oneof ``kind``
     - :pr:`666`
   * - 0.3.57
     - Validation
     - Every reaction needs ``provenance``, unless
       ``ValidationOptions.require_provenance`` is ``False``.
     - :pr:`686`
   * - 0.3.69
     - Schema
     - ``ProductCompound.Texture`` moved to the top-level ``Texture``, which
       ``ReactionInput``, ``Compound``, and ``CrudeComponent`` also carry.
     - :pr:`698`
   * - 0.3.86
     - Validation
     - Every dataset needs a ``name`` and a ``description``.
     - :pr:`737`
   * - 0.5.7
     - ORM
     - ``add_datasets`` streams ``.parquet`` inputs. Until 0.10.2, which hashes every
       format the same way, the first load of a dataset as Parquet after loading it
       from ``.pb.gz`` reads as a change to its content, and needs ``--overwrite``.
     - :pr:`803`
   * - 0.6.0
     - Install
     - Requires Python 3.11 or later.
     - :pr:`808`
   * - 0.6.13
     - Python
     - ``message_helpers.fetch_dataset`` downloads from the Hugging Face mirror,
       preferring ``.parquet``, and returns the path to the file rather than a
       ``Dataset``.
     - :pr:`824`
   * - 0.6.29
     - Python
     - File I/O renamed to ``load_*`` and ``save_*``: ``message_helpers.write_message``
       to ``save_message``, ``templating.read_spreadsheet`` to ``load_spreadsheet``,
       and the ``read_*`` and ``write_*`` functions of ``parquet_dataset`` to
       ``load_*`` and ``save_*``. The old names stay as deprecated aliases until
       0.8.1.
     - :pr:`833`
   * - 0.6.30
     - Python
     - ``ord_schema.parquet_dataset`` renamed to ``ord_schema.parquet``, and the new
       ``ord_schema.datasets`` reads and writes a dataset in any format. The old
       module stays as a deprecated alias until 0.8.1.
     - :pr:`818`
   * - 0.6.31
     - Python
     - ``resolvers.name_resolve`` renamed to ``resolve_name``, and the ``--input`` flag
       of ``build_dataset.py`` and ``validate_dataset.py`` to ``--input_pattern``. The
       old names stay as deprecated aliases until 0.8.1.
     - :pr:`847`
   * - 0.7.0
     - Install
     - Optional dependencies moved to extras, and a missing one raises ``ImportError``
       where it is used: ``huggingface`` for ``fetch_dataset``, which moved to
       ``ord_schema.huggingface``, and ``orm`` for ``ord_schema.orm``. Install them as
       ``pip install "ord-schema[huggingface,orm]"``.
     - :pr:`846`
   * - 0.8.0
     - ORM
     - The database is split into ``ord``, ``public``, and ``derived`` schemas, with
       UUIDv7 primary keys, and Parquet ingest copies rows in bulk. The package has
       no migration for a database built by an earlier release; load the datasets
       into a new one.
     - :pr:`859`, :pr:`875`, :pr:`877`
   * - 0.8.1
     - Python
     - Deprecated aliases from 0.6.29 through 0.6.31 removed: the
       ``ord_schema.parquet_dataset`` module, the ``read_*`` and ``write_*``
       functions, ``message_helpers.write_dataset`` (use
       ``datasets.save_dataset``), ``resolvers.name_resolve``, and the ``--input``
       flag.
     - :pr:`909`
   * - 0.8.1
     - Python
     - ``process_dataset.py``, the submission pipeline, moved to the
       `ord-data <https://github.com/open-reaction-database/ord-data>`__ repository.
     - :pr:`908`
   * - 0.8.3
     - Python
     - ``datasets.load_dataset`` returns a ``parquet.DatasetView`` for a ``.parquet``
       file; pass ``as_dataset=True`` for a ``Dataset`` message.
     - :pr:`934`
   * - 0.9.0
     - Python
     - ``ord_schema.frozen_message`` removed.
     - :pr:`941`
   * - 0.9.0
     - ORM
     - Reaction classification removed, with the ``--classify_reactions`` and
       ``--classify_jobs`` flags of ``add_datasets`` and the ``reaction-class`` extra.
     - :pr:`978`
   * - 0.9.2
     - Install
     - The ``ord-schema`` and ``ord-schema-protobufjs`` npm packages are no longer
       published; 0.9.1 is the last version of each. Releases go to PyPI and to the
       Buf Schema Registry as ``buf.build/open-reaction-database/ord-schema``.
     - :pr:`1101`
   * - 0.9.6
     - Validation
     - A ``DateTime`` must be an ISO 8601 date (``YYYY-MM-DD``) or time
       (``YYYY-MM-DDTHH:MM:SS``, with up to six digits of fractional seconds),
       optionally followed by ``Z`` or ``±HH:MM``.
     - :pr:`1131`
   * - 0.10.0
     - Validation
     - A time without a UTC offset draws a warning, and is an error in a
       ``RecordEvent.time`` dated after 2026-10-22.
     - :pr:`1154`
   * - 0.10.0
     - ORM
     - ``ord_schema.orm`` is deprecated, and importing it emits a
       ``DeprecationWarning``. The derived Parquet artifacts and ``ord_schema.search``
       take its place.
     - :pr:`1150`
   * - 0.10.2
     - Python
     - Importing ``ord_schema`` no longer configures the root logger. Code that
       relied on that for its log output calls
       ``ord_schema.logging.configure_logging()``.
     - :pr:`1215`
   * - 0.10.2
     - ORM
     - A dataset's ``md5`` is computed the same way for every format. A dataset that
       an earlier release loaded from a format other than Parquet reads as changed the
       next time it is loaded, and needs ``--overwrite`` once.
     - :pr:`1216`

Since 0.9.0, CI runs ``buf breaking`` with its ``FILE`` rules against ``main``
(:pr:`1034`), and since 0.9.1 against the latest release as well (:pr:`1089`). A pull
request that renames or removes a field, enum value, or type fails those checks unless
``buf.yaml`` exempts the change.
