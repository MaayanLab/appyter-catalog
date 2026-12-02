{{- define "appyter.name" -}}
{{- required "name is required (the appyter's name, as in its appyter.json)" .Values.name -}}
{{- end -}}

{{/* kubernetes resource names must be lowercase dns labels */}}
{{- define "appyter.fullname" -}}
{{- printf "appyter-%s" (include "appyter.name" . | lower | replace "_" "-" | replace "." "-") | trunc 63 | trimSuffix "-" -}}
{{- end -}}

{{- define "appyter.image" -}}
{{- $repository := .Values.image.repository | default (printf "maayanlab/appyter-%s" (include "appyter.name" . | lower)) -}}
{{- $image := printf "%s:%s" $repository (required "image.tag is required (the appyter's version)" .Values.image.tag | toString) -}}
{{- if .Values.image.digest -}}
{{- $image = printf "%s@%s" $image .Values.image.digest -}}
{{- end -}}
{{- $image -}}
{{- end -}}

{{- define "appyter.prefix" -}}
{{- printf "/%s/" (include "appyter.name" .) -}}
{{- end -}}

{{- define "appyter.publicUrl" -}}
{{- if .Values.publicUrl -}}
{{- printf "%s%s" (trimSuffix "/" .Values.publicUrl) (include "appyter.prefix" .) -}}
{{- else -}}
{{- printf "%s://%s%s" (ternary "https" "http" .Values.tls.enabled) .Values.host (include "appyter.prefix" .) -}}
{{- end -}}
{{- end -}}

{{- define "appyter.dataDirSecret" -}}
{{- .Values.dataDir.existingSecret | default (printf "%s-data-dir" (include "appyter.fullname" .)) -}}
{{- end -}}

{{- define "appyter.labels" -}}
app.kubernetes.io/name: appyter
app.kubernetes.io/instance: {{ .Release.Name }}
app.kubernetes.io/managed-by: {{ .Release.Service }}
helm.sh/chart: {{ printf "%s-%s" .Chart.Name .Chart.Version }}
{{- end -}}

{{- define "appyter.selectorLabels" -}}
app.kubernetes.io/name: appyter
app.kubernetes.io/instance: {{ .Release.Name }}
{{- end -}}

{{/* executions report progress to the appyter directly through its service */}}
{{- define "appyter.internalUrl" -}}
{{- printf "http://%s.%s.svc:5000" (include "appyter.fullname" .) .Release.Namespace -}}
{{- end -}}

{{/* APPYTER_EXECUTOR: submit to the orchestrator which runs executions as kubernetes jobs with this image */}}
{{- define "appyter.executor" -}}
{{- if .Values.executor -}}
{{- .Values.executor -}}
{{- else if .Values.execution.orchestrator -}}
{{- $opts := list -}}
{{- if not .Values.execution.fuse -}}
{{- $opts = append $opts "fuse=false" -}}
{{- end -}}
{{- range $kind, $values := .Values.execution.resources -}}
{{- range $key, $value := $values -}}
{{- $opts = append $opts (printf "resources.%s.%s=%v" $kind $key $value) -}}
{{- end -}}
{{- end -}}
{{- $kube := printf "kube::%s" (include "appyter.image" .) -}}
{{- if $opts -}}
{{- $kube = printf "%s#?%s" $kube (join "&" $opts) -}}
{{- end -}}
{{- printf "dispatch::%s#?params.executor=%s" (trimSuffix "/" .Values.execution.orchestrator) (urlquery $kube) -}}
{{- end -}}
{{- end -}}
