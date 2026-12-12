SELECT
	m.measurement_id,
	c.SMILES,
	l.keyid,
	p.name,
	m.value,
	meth.name,
	m.temperature,
	i.identifier,
	df.name,
	df.description
FROM measurements m
JOIN compounds c USING(compound_id)
JOIN identifiers i USING(compound_id)
JOIN methods meth USING(method_id)
JOIN citations c USING(citation_id)
JOIN property_types p USING(property_type_id)
JOIN literature l ON l.literature_id = c.source_id
LEFT JOIN measurement_flags mf USING(measurement_id)
LEFT JOIN data_flags df USING(data_flag_id)
WHERE l.keyid IN (
    "citation_keyid_1",
    "citation_keyid_2"
)
AND p.name = "property name"
ORDER BY l.keyid ASC,m.value DESC;
