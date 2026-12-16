import java.nio.file.Files
import java.nio.file.Path
import java.security.DigestOutputStream
import java.security.MessageDigest
import nextflow.trace.TraceObserver

/**
 * Optional compatibility bridge for run_batches.sh. Observe completed publishes,
 * never the work directory or the names in the original sample sheet.
 */
class ReportPublications implements TraceObserver {
    private final Path root
    private final Path destination
    private final Set<String> entries = new LinkedHashSet<>()
    private volatile boolean failed

    ReportPublications(Path root, Path destination) {
        this.root = root.toAbsolutePath().normalize()
        this.destination = destination
    }

    static void install(outdir, log) {
        def target = System.getenv('TBLITE_REPORT_EVENTS')
        if (!target) return
        try {
            // Nextflow 25.10 split the previous observer list into V1 and V2.
            // If these internal hooks change, leave no part. The caller will scan.
            def session = nextflow.Global.session
            def observers = session.hasProperty('observersV1') ? session.observersV1 : session.observers
            observers.add(new ReportPublications(Path.of(outdir.toString()), Path.of(target)))
        } catch (Exception ex) {
            log.warn "Журнал публикации недоступен. Будет использован обход каталогов. ${ex.message}"
        }
    }

    private synchronized void record(Path path) {
        String name = root.relativize(path).toString()
        if (name.contains('\n') || name.contains('\r') || name.contains('\t'))
            throw new IllegalArgumentException("Invalid published path")
        entries.add(name)
    }

    void onFilePublish(Path target) {
        onFilePublish(target, null)
    }

    void onFilePublish(Path target, Path source) {
        try {
            Path path = target.toAbsolutePath().normalize()
            if (!path.startsWith(root) || path == root) return
            // This publisher emits entire directories. Expand just the new tree
            // at publication time, so reports need no later recursive search.
            if (path.startsWith(root.resolve('is6110'))) {
                // In copy mode the source tree is authoritative. The destination
                // directory may contain extra entries from an earlier publication.
                Path tree = source != null && Files.exists(source) ? source : path
                Files.walk(tree).withCloseable { paths ->
                    paths.filter { !Files.isDirectory(it) }.forEach {
                        record(path.resolve(tree.relativize(it)))
                    }
                }
            } else {
                record(path)
            }
        } catch (Exception ex) {
            failed = true
            System.err.println("Не удалось зарегистрировать публикацию: ${ex.message}")
        }
    }

    synchronized void onFlowComplete() {
        if (failed || !entries) return
        // The shell accepts the part only after successful process exit.
        def digest = MessageDigest.getInstance('SHA-256')
        Path pending = destination.resolveSibling(destination.fileName.toString() + '.partial')
        Files.newOutputStream(pending, java.nio.file.StandardOpenOption.CREATE_NEW).withCloseable { out ->
            new DigestOutputStream(out, digest).withCloseable { stream ->
                stream.withWriter('UTF-8') { writer ->
                    entries.each { name -> writer.write(name + '\n') }
                }
            }
        }
        Files.writeString(pending, "#sha256\t${digest.digest().encodeHex()}\n".toString(),
                          java.nio.file.StandardOpenOption.APPEND)
        Files.move(pending, destination, java.nio.file.StandardCopyOption.ATOMIC_MOVE)
    }
}
