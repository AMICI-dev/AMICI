PEtab SciML: Fixed the import of PEtab v2 problems whose experiment periods
reference condition IDs that are not defined in any condition table, but only
select array data. Such condition IDs are now skipped when determining the
indicator variables to be converted to fixed parameters.
