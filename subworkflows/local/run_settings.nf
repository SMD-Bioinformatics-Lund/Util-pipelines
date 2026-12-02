import groovy.json.JsonOutput
import java.nio.file.Files
import java.nio.file.StandardOpenOption

def saveRunSettings(workflow, params) {
    def started_at = workflow.start.toInstant().toString()
    def settings = [
        pipeline: workflow.manifest.name,
        run_name: workflow.runName,
        session_id: workflow.sessionId.toString(),
        started_at: started_at,
        resumed: workflow.resume,
        nextflow_version: nextflow.version.toString(),
        commit_id: workflow.commitId,
        profile: workflow.profile,
        container_engine: workflow.containerEngine,
        launch_dir: workflow.launchDir.toString(),
        work_dir: workflow.workDir.toString(),
        output_dir: workflow.outputDir.toString(),
        config_files: workflow.configFiles.collect { it.toString() },
        params: new TreeMap(params)
    ]
    def json = JsonOutput.prettyPrint(JsonOutput.toJson(settings))
    def directory = Files.createDirectories(workflow.outputDir.resolve('pipeline_info'))
    def timestamp = started_at.replace(':', '')
    Files.writeString(directory.resolve("run-settings-${timestamp}-${workflow.runName}.json"),
                      json + '\n', StandardOpenOption.CREATE_NEW)
}
