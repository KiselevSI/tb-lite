"""Reservation accounting, NOT OS enforcement."""
from dataclasses import dataclass


@dataclass
class Resources:
    max_cpus: int
    max_memory: int
    max_jobs: int | None = None
    cpus: int = 0
    memory: int = 0
    jobs: int = 0

    def validate(self, cpus, memory, name):
        if cpus > self.max_cpus or memory > self.max_memory:
            raise ValueError(f"{name}: заявка {cpus} CPU / {memory} bytes превышает общий бюджет "
                             f"{self.max_cpus} CPU / {self.max_memory} bytes")

    def fits(self, cpus, memory):
        return (self.cpus + cpus <= self.max_cpus and self.memory + memory <= self.max_memory
                and (self.max_jobs is None or self.jobs < self.max_jobs))

    def reserve(self, cpus, memory):
        if not self.fits(cpus, memory):
            raise RuntimeError("Недостаточно свободного резерва")
        self.cpus += cpus
        self.memory += memory
        self.jobs += 1

    def release(self, cpus, memory):
        self.cpus -= cpus
        self.memory -= memory
        self.jobs -= 1
        if min(self.cpus, self.memory, self.jobs) < 0:
            raise RuntimeError("Повреждён учёт ресурсов")
