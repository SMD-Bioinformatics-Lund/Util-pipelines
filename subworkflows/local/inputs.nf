import groovy.json.JsonSlurper
import java.nio.file.Files
import java.nio.file.Path

def inputPath(value, Path base, String name, boolean directory = false) {
    if (!value) {
        error "Provide ${name}"
    }
    def path = base.resolve(value.toString()).toAbsolutePath().normalize()
    if (directory ? !Files.isDirectory(path) : !Files.isRegularFile(path)) {
        error "Missing ${directory ? 'directory' : 'file'} for ${name}: ${path}"
    }
    path
}

def readSamplesheet(input, Path schema, String dataColumn, String memberColumn = null, List metadataColumns = [],
                    List extraKeyColumns = []) {
    def sheet = inputPath(input, launchDir, '--input')
    // Keep identifiers such as 001 as text, exactly as they appear in BAM or VCF.
    def rows = sheet.splitCsv(quote: '"', strip: true)
    if (rows.size() < 2) {
        error 'The samplesheet must contain at least one data row'
    }
    def columns = rows[0]
    columns[0] = columns[0].replaceFirst(/^\uFEFF/, '')
    def fields = new JsonSlurper().parse(schema.toFile()).items
    if (!columns.containsAll(fields.required) || columns.toSet().size() != columns.size()) {
        error "Use unique samplesheet headers including ${fields.required.join(', ')}"
    }

    def labels = [] as Set
    rows.drop(1).withIndex(2).collect { values, line ->
        if (values.size() > columns.size()) {
            error "CSV row ${line} has more fields than the header"
        }
        def row = [columns, values].transpose().collectEntries()
        fields.properties.each { name, field ->
            def value = row[name]
            if (!value && name in fields.required) {
                error "Required field '${name}' is empty on CSV row ${line}"
            }
            if (value && ((field.pattern && !(value ==~ field.pattern)) || (field.enum && !(value in field.enum)))) {
                error "Invalid ${name} on CSV row ${line}"
            }
        }

        def id = row.label ?: row.sample
        def member = memberColumn ? row[memberColumn] : null
        def extra_keys = extraKeyColumns.collect { row[it] ?: '' }
        if (!labels.add([id, member ?: '', *extra_keys])) {
            def extra = extraKeyColumns.findAll { row[it] }.collect { " and ${it} '${row[it]}'" }.join()
            error memberColumn ? "Duplicate ${memberColumn} '${member}' for label '${id}'${extra}" :
                   "Duplicate samplesheet label '${id}'. Set a unique label for each row."
        }
        def path = inputPath(row[dataColumn], sheet.parent, "${dataColumn} for ${id}")
        def meta = [id: id, sample: row.sample, sex: row.sex ?: '0']
        metadataColumns.each { name -> meta[name] = row[name] }
        extraKeyColumns.findAll { row[it] }.each { name -> meta[name] = row[name] }
        if (memberColumn) {
            meta[memberColumn] = member
        }
        tuple(meta, path)
    }
}

def referenceFiles(value) {
    def fasta = inputPath(value, launchDir, '--fasta')
    if (fasta.name.endsWith('.gz') || fasta.name.endsWith('.bgz')) {
        error '--fasta requires an uncompressed reference FASTA with an adjacent .fai'
    }
    def fai = inputPath("${fasta}.fai", launchDir, 'reference FASTA index')
    tuple(fasta, fai)
}
